"""Best-effort QuantumATK result exporter.

Run this with QuantumATK's atkpython. It only exports data reachable through
the installed QuantumATK API; unsupported objects are reported, not fabricated.
"""
from __future__ import annotations
from pathlib import Path
import argparse, csv, json

def as_float_list(values):
    out=[]
    for v in values:
        try:
            if hasattr(v,'inUnitsOf'):
                out.append(float(v.inUnitsOf(eV)))
            else:
                out.append(float(v))
        except Exception:
            out.append(float(v))
    return out

def export_quantumatk(path, output):
    from NL.CommonConcepts.Configurations import nlread
    from NL.CommonConcepts.PhysicalQuantity import eV
    path=Path(path);output=Path(output);output.mkdir(parents=True,exist_ok=True)
    objects=nlread(str(path))
    exported=[];skipped=[]
    for idx,obj in enumerate(objects):
        cname=obj.__class__.__name__
        stem=f'{path.stem}_{idx:03d}_{cname}'
        try:
            if 'Bandstructure' in cname or 'BandStructure' in cname:
                energies=obj.evaluate()
                try: energies=energies.inUnitsOf(eV)
                except Exception: pass
                rows=[]
                for k,vals in enumerate(energies):
                    for b,e in enumerate(vals): rows.append([k,b,float(e)])
                out=output/(stem+'.csv')
                with out.open('w',newline='',encoding='utf-8') as f:
                    w=csv.writer(f);w.writerow(['k_index','band','energy_eV']);w.writerows(rows)
                exported.append({'object':cname,'file':str(out),'kind':'band'})
            elif 'DensityOfStates' in cname:
                energies=obj.energies().inUnitsOf(eV)
                dos=obj.evaluate()
                try: dos=dos.inUnitsOf(1/eV)
                except Exception: pass
                out=output/(stem+'.csv')
                with out.open('w',newline='',encoding='utf-8') as f:
                    w=csv.writer(f);w.writerow(['energy_eV','dos']);w.writerows(zip([float(x) for x in energies],[float(x) for x in dos]))
                exported.append({'object':cname,'file':str(out),'kind':'dos'})
            elif any(key in cname for key in ('ElectronDensity','ElectronDifferenceDensity','ElectronLocalizationFunction','LocalDensityOfStates')):
                out=output/(stem+'.cube')
                obj.nlprint(str(out))
                exported.append({'object':cname,'file':str(out),'kind':'volumetric'})
            else:
                skipped.append({'object':cname,'reason':'No exporter implemented for this object class'})
        except Exception as exc:
            skipped.append({'object':cname,'reason':str(exc)})
    manifest={'source':str(path),'exported':exported,'skipped':skipped}
    (output/(path.stem+'_quantumatk_export.json')).write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    return manifest

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('result_file')
    p.add_argument('output')
    a=p.parse_args()
    print(json.dumps(export_quantumatk(a.result_file,a.output),indent=2))
