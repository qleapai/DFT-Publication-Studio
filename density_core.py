"""CASTEP / Materials Studio density export. Internal units: Angstrom, e/A^3."""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import csv, hashlib, json, re, shutil, subprocess, sys, time
import xml.etree.ElementTree as ET
import numpy as np
from ase import Atoms
from ase.data import atomic_numbers
from ase.io import write
from ase.io.cube import read_cube
from ase.units import Bohr

@dataclass
class Density:
    atoms: Atoms
    values: np.ndarray
    origin: np.ndarray
    name: str
    kind: str
    source: Path

def classify(name):
    s = name.lower()
    if 'elf' in s or 'localisation' in s or 'localization' in s: return 'ELF'
    if any(x in s for x in ('difference', 'chdiff', 'cdd')): return 'CDD'
    if 'spin' in s or 'alpha' in s or 'beta' in s: return 'spin/component'
    if 'density' in s or 'den_fmt' in s or 'charg' in s: return 'total'
    return 'unknown'

def vector(value):
    a = np.fromstring(value, sep=',')
    if a.size != 3 or not np.isfinite(a).all(): raise ValueError('Invalid 3-vector')
    return a

def read_xsd(path):
    path = Path(path)
    root = ET.parse(path).getroot()
    fields = list(root.iter('FloatField'))
    if not fields: return []
    groups = list(root.iter('SpaceGroup'))
    if len(groups) != 1: raise ValueError('Expected a single periodic structure')
    sg = groups[0]
    if sg.get('ITNumber', '1') != '1':
        raise ValueError('Export the structure as P1 in Materials Studio first (symmetry expansion required).')
    cell = np.array([vector(sg.attrib[x+'Vector']) for x in 'ABC'])
    elements, positions, source_ids, user_ids = [], [], [], []
    for a in root.iter('Atom3d'):
        if 'Components' not in a.attrib: continue # display images are not additional atoms
        element = a.attrib['Components']
        if element not in atomic_numbers: raise ValueError('Unsupported mixed occupancy: '+element)
        elements.append(element)
        positions.append(vector(a.attrib['XYZ']))
        source_ids.append(a.get('ID',''));user_ids.append(a.get('UserID',''))
    if not elements: raise ValueError('No atoms in XSD')
    atoms = Atoms(elements, scaled_positions=positions, cell=cell, pbc=True)
    atoms.new_array('source_xsd_id',np.array(source_ids,dtype=str))
    atoms.new_array('source_user_id',np.array(user_ids,dtype=str))
    result = []
    for f in fields:
        shape = np.array([int(f.attrib[f'NumDataPoints{i}']) for i in (1,2,3)])
        if np.any(shape < 2): raise ValueError('Grid must have at least 2 points per direction')
        # XSD AxisVectors span first through last stored sample, NOT a full cell.
        spans = np.array([vector(f.attrib[f'AxisVector{i}']) for i in (1,2,3)])
        gridcell = spans * (shape / (shape-1))[:, None]
        if f.get('Periodicity') != '3' or not np.allclose(gridcell, cell, atol=1e-5):
            raise ValueError('Grid does not cover the periodic structure cell; export a full-cell field.')
        flat = np.fromstring(','.join(v.attrib['Values'] for v in f.iter('FieldValues')), sep=',')
        if flat.size != np.prod(shape) or flat.size != int(f.attrib['NumberOfFieldValues']):
            raise ValueError('Incomplete XSD density grid')
        if not np.isfinite(flat).all(): raise ValueError('Nonfinite density values')
        name = f.get('Name', 'unnamed field')
        # Z-fast order checked against MaterialsScript ProbeVoxelPosition.
        result.append(Density(atoms.copy(), flat.reshape(tuple(shape)), vector(f.get('Origin','0,0,0')), name, classify(name), path))
    return result

def read_cube_density(path, kind='unknown', units='e/bohr^3'):
    with open(path) as handle: obj = read_cube(handle)
    vals = obj['data']
    if units == 'e/bohr^3': vals = vals / Bohr**3
    elif units != 'e/A^3': raise ValueError('Select cube density units')
    if not np.isfinite(vals).all(): raise ValueError('Nonfinite cube data')
    return Density(obj['atoms'], vals, obj['origin'], Path(path).stem, kind, Path(path))

def write_cube_density(d, path):
    """Standard Gaussian cube: coordinates in bohr, density in e/bohr^3."""
    path = Path(path)
    with path.open('w', newline='\n') as f:
        f.write(d.name.replace('\n',' ')+'\n')
        f.write('Density e/bohr^3; geometry bohr; OUTER X MIDDLE Y INNER Z\n')
        f.write(f'{len(d.atoms):5d} '+ ' '.join(f'{x:18.11f}' for x in d.origin/Bohr)+'\n')
        for n, cellvec in zip(d.values.shape, d.atoms.cell):
            f.write(f'{n:5d} '+' '.join(f'{x:18.11f}' for x in cellvec/n/Bohr)+'\n')
        for z, xyz in zip(d.atoms.numbers, d.atoms.positions/Bohr):
            f.write(f'{z:5d} {float(z):12.6f} '+' '.join(f'{x:18.11f}' for x in xyz)+'\n')
        flat = (d.values*Bohr**3).ravel()
        for start in range(0,len(flat),6):
            f.write(' '.join(f'{v: .10E}' for v in flat[start:start+6])+'\n')

def slug(s): return re.sub(r'[^A-Za-z0-9._-]+','_',s).strip('_')

def atom_index(atoms):
    return [dict(atom=i+1,label=f'{a.symbol}{i+1}',element=a.symbol,
        source_user_id=str(atoms.arrays.get('source_user_id',['']*len(atoms))[i]),
        source_xsd_id=str(atoms.arrays.get('source_xsd_id',['']*len(atoms))[i]),
        x_A=float(a.position[0]),y_A=float(a.position[1]),z_A=float(a.position[2])) for i,a in enumerate(atoms)]

def export_density(d, directory):
    directory = Path(directory); directory.mkdir(parents=True, exist_ok=True)
    base = slug(d.source.stem+'__'+d.name)
    cube = directory/(base+'.cube')
    write_cube_density(d,cube)
    cif = directory/(base+'.cif'); write(cif,d.atoms)
    check = read_cube_density(cube,d.kind)
    if not np.allclose(check.values,d.values,rtol=1e-8,atol=1e-10): raise ValueError('Cube round-trip density validation failed')
    if not np.allclose(check.atoms.positions,d.atoms.positions,atol=1e-8): raise ValueError('Cube atom validation failed')
    if not np.allclose(check.atoms.cell,d.atoms.cell,atol=1e-8): raise ValueError('Cube cell validation failed')
    dv = d.atoms.get_volume()/d.values.size
    index=atom_index(d.atoms)
    index_file=directory/(base+'.atom_index.csv')
    with index_file.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=['atom','label','element','source_user_id','source_xsd_id','x_A','y_A','z_A'])
        writer.writeheader();writer.writerows(index)
    report = dict(source=str(d.source),source_sha256=hashlib.sha256(d.source.read_bytes()).hexdigest(),
        field=d.name,kind=d.kind,atoms=len(d.atoms),grid=list(d.values.shape),
        cell_A=d.atoms.cell.tolist(),origin_A=d.origin.tolist(),input_units='e/A^3',cube_units='e/bohr^3',
        minimum_e_A3=float(d.values.min()),maximum_e_A3=float(d.values.max()),
        integral_e=float(d.values.sum()*dv),positive_integral_e=float(d.values[d.values>0].sum()*dv),
        negative_integral_e=float(d.values[d.values<0].sum()*dv),
        cube=str(cube),structure=str(cif),atom_index_file=str(index_file),roundtrip_verified=True,
        bader_status='Requires total electron density and pseudopotential ionic charges; CDD alone is insufficient.' if d.kind=='CDD' else 'Not run')
    report['atom_index']=index
    (directory/(base+'.json')).write_text(json.dumps(report,indent=2),encoding='utf-8')
    return report

def scan(folder):
    extensions={'.xsd','.cube','.cub','.den_fmt','.chdiff_fmt','.check','.castep_bin','.cell','.chdiff','.grd'}
    return sorted(p for p in Path(folder).rglob('*') if p.is_file() and p.suffix.lower() in extensions and 'VESTA_exports' not in p.parts)

def batch_export(folder, output=None, log=print, auto_bader=False):
    folder=Path(folder); output=Path(output) if output else folder/'VESTA_exports'/time.strftime('%Y%m%d_%H%M%S')
    output.mkdir(parents=True,exist_ok=True)
    reports=[]; errors=[]; bader_runs=[]
    inputs=scan(folder)
    vendor=Path(__file__).resolve().parent/'vendor'
    for p in inputs:
        if output == p or output in p.parents: continue
        if p.suffix.lower() != '.xsd': continue
        try:
            fields=read_xsd(p)
            for d in fields:
                target=output/p.parent.relative_to(folder)
                report=export_density(d,target); reports.append(report)
                log(f"Exported {d.name}: {len(d.atoms)} atoms, {d.values.shape}")
        except Exception as e:
            errors.append({'source':str(p),'error':str(e)}); log(f'ERROR {p.name}: {e}')
    for p in inputs:
        if output in p.parents: continue
        if p.suffix.lower() not in {'.check','.castep_bin','.den_fmt','.chdiff_fmt','.chdiff'}:continue
        try:
            structure=next((p.with_suffix(ext) for ext in ('.cell','.cif','.xsd','.check') if p.with_suffix(ext).exists() and p.with_suffix(ext)!=p),None)
            target=output/p.parent.relative_to(folder)/('native_'+slug(p.name))
            report=convert_castep(p,target,vendor/'c2x',structure)
            reports.append(report);log('Converted native CASTEP file: '+p.name)
        except Exception as e:
            errors.append({'source':str(p),'error':str(e)});log(f'ERROR {p.name}: {e}')
    from bader_package import prepare_packages, run_packages
    package_root,jobs=prepare_packages(reports,output)
    log(f'Bader input folders: {sum(j["status"]=="ready" for j in jobs)} ready, {sum(j["status"]!="ready" for j in jobs)} incomplete')
    if auto_bader:
        outcomes=run_packages(package_root,vendor/'bader-src/bader',log=log)
        bader_runs=[r for r in outcomes if r['status']=='complete']
        errors.extend(r for r in outcomes if r['status']=='error')
    manifest={'exports':reports,'errors':errors,'bader_runs':bader_runs,'bader_status':f'{len(bader_runs)} calculations completed' if bader_runs else 'Not run: total density and matching CASTEP ionic valences required. CDD alone is insufficient.'}
    manifest['bader_inputs']=str(package_root);manifest['bader_packages']=jobs
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    with (output/'density_summary.csv').open('w',newline='') as f:
        keys=['source','field','kind','atoms','grid','integral_e','positive_integral_e','negative_integral_e','cube']
        writer=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');writer.writeheader();writer.writerows(reports)
    if not reports: log('No embedded XSD density grids found. Use the CASTEP/cube tab for raw CASTEP files.')
    return output,manifest

def ionic_charges(castep):
    text=Path(castep).read_text(errors='replace')
    pairs=re.findall(r'Element:\s*(\w+)\s+Ionic charge:\s*([\d.]+)',text)
    result={}
    for el,q in pairs:
        if el in result and result[el]!=float(q): raise ValueError('Conflicting pseudopotentials for '+el)
        result[el]=float(q)
    if not result: raise ValueError('No pseudopotential ionic charges found in .castep output')
    return result

def wslpath(path):
    p=Path(path).resolve().as_posix()
    if len(p)>2 and p[1]==':': return '/mnt/'+p[0].lower()+p[2:]
    raise ValueError('WSL backend requires a local drive path')

def backend_path(name):
    import os
    native = Path(__file__).resolve().parent/'native_bin'/(name + ('.exe' if sys.platform=='win32' else ''))
    return os.getenv('DFT_'+name.upper()) or (str(native) if native.is_file() else shutil.which(name) or name)

def run_backend(executable, args, cwd, distro='Ubuntu'):
    import os
    candidate=Path(executable)
    executable=(candidate if candidate.is_file() else Path(backend_path(candidate.stem))).resolve()
    if not executable.is_file(): raise ValueError('Backend executable not found: '+str(executable))
    if executable.suffix.lower()=='.exe' or sys.platform!='win32': cmd=[str(executable),*args]
    else: cmd=['wsl','-d',distro,'--cd',wslpath(cwd),'--',wslpath(executable),*args]
    proc=subprocess.run(cmd,cwd=cwd,capture_output=True,text=True,errors='replace',timeout=1800,
        creationflags=subprocess.CREATE_NO_WINDOW if sys.platform=='win32' else 0)
    Path(cwd,'backend.log').write_text(proc.stdout+'\n'+proc.stderr,encoding='utf-8')
    if proc.returncode: raise RuntimeError(f'Backend exited {proc.returncode}. See {Path(cwd,"backend.log")}')
    return proc.stdout

def convert_castep(source, output, backend, structure=None, difference=False, distro='Ubuntu'):
    """Use c2x for native CASTEP grids; never infer axes from density alone."""
    source=Path(source).resolve(); output=Path(output).resolve()
    output.mkdir(parents=True,exist_ok=False)
    if source.suffix.lower() not in {'.check','.castep_bin','.den_fmt','.chdiff_fmt','.chdiff'}:
        raise ValueError('Choose .check, .castep_bin, .den_fmt, .chdiff_fmt or .chdiff')
    input_name='input.den_fmt' if source.suffix.lower()=='.chdiff_fmt' else source.name
    shutil.copy2(source,output/input_name)
    args=['-c','-u','-15','--cube']
    kind='CDD' if difference or 'chdiff' in source.suffix.lower() else 'total'
    if source.suffix.lower()=='.chdiff':
        if not structure or Path(structure).suffix.lower() not in {'.cell','.check'}:
            raise ValueError('Binary .chdiff requires a matching .cell or .check')
        target=source.stem+Path(structure).suffix
        shutil.copy2(structure,output/target);args+=['-d',target]
    elif source.suffix.lower() in {'.den_fmt','.chdiff_fmt'}:
        if not structure: raise ValueError('Formatted density needs matching .cell/.cif/.xsd for atom overlay')
        if Path(structure).suffix.lower()=='.xsd':
            from ase.io import read
            atoms=read(structure); write(output/'structure.cif',atoms);target='structure.cif'
        else:
            target='structure'+Path(structure).suffix;shutil.copy2(structure,output/target)
        args+=['--merge',input_name,target]
    else:
        if difference:
            companion=source.with_suffix('.chdiff')
            if not companion.exists(): raise ValueError('Matching .chdiff file is missing')
            shutil.copy2(companion,output/companion.name);args+=['-d']
        args+=[source.name]
    args+=['converted.cube']
    run_backend(backend,args,output,distro)
    d=read_cube_density(output/'converted.cube',kind)
    if len(d.atoms)==0: raise ValueError('Converted grid has no structure')
    d.name='CASTEP '+('density difference' if kind=='CDD' else 'total density');d.source=source
    return export_density(d,output)

def run_bader(d, output, backend, valences, reference=None, distro='Ubuntu', mapping=None):
    if d.kind!='total': raise ValueError('Bader requires total electron density, not CDD, spin, or unidentified data.')
    if d.values.min() < -max(1e-8, d.values.max()*1e-7):
        raise ValueError('Density contains significant negative values; confirm that it is total density.')
    for el in d.atoms.get_chemical_symbols():
        if el not in valences: raise ValueError('Missing pseudopotential ionic charge for '+el)
    mapping=mapping or atom_index(d.atoms)
    if len(mapping)!=len(d.atoms):raise ValueError('Atom index table has the wrong atom count')
    for i,(m,a) in enumerate(zip(mapping,d.atoms)):
        if m['atom']!=i+1 or m['element']!=a.symbol or not np.allclose([m['x_A'],m['y_A'],m['z_A']],a.position,atol=1e-6):
            raise ValueError('Atom index table does not match density structure')
    if reference is not None:
        if reference.kind!='total': raise ValueError('Reference must be total electron density')
        if reference.values.shape!=d.values.shape or not np.allclose(reference.atoms.cell,d.atoms.cell) or not np.allclose(reference.origin,d.origin):
            raise ValueError('Reference grid, origin and cell must match integration density')
        if not np.array_equal(reference.atoms.numbers,d.atoms.numbers) or not np.allclose(reference.atoms.positions,d.atoms.positions):
            raise ValueError('Reference atoms must match the integration density')
        if reference.values.min() < -1e-8: raise ValueError('Negative reference density')
    output=Path(output); output.mkdir(parents=True,exist_ok=False)
    write_cube_density(d,output/'density.cube')
    args=['density.cube','-b','neargrid']
    if reference is not None:
        write_cube_density(reference,output/'reference.cube');args+=['-ref','reference.cube']
    run_backend(backend,args,output,distro)
    acf=output/'ACF.dat'
    if not acf.exists(): raise RuntimeError('Bader did not produce ACF.dat; inspect backend.log')
    rows=[]
    for line in acf.read_text().splitlines():
        parts=line.split()
        if len(parts)>=7 and parts[0].isdigit():
            i=int(parts[0])-1
            if i!=len(rows) or i>=len(d.atoms): raise ValueError('Unexpected atom indexing in ACF.dat')
            el=d.atoms[i].symbol; electrons=float(parts[4])
            rows.append(dict(atom=i+1,label=f'{el}{i+1}',element=el,source_user_id=mapping[i].get('source_user_id',''),source_xsd_id=mapping[i].get('source_xsd_id',''),x_A=d.atoms.positions[i,0],y_A=d.atoms.positions[i,1],z_A=d.atoms.positions[i,2],
                ionic_valence_e=valences[el],bader_electrons=electrons,net_charge_e=valences[el]-electrons))
    if len(rows)!=len(d.atoms): raise ValueError('Incomplete Bader atom results')
    with (output/'bader_charges.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    charged=d.atoms.copy();charged.set_initial_charges([r['net_charge_e'] for r in rows]);write(output/'bader_structure.extxyz',charged)
    # Charged atom labels are visible in VESTA when atom labels are enabled.
    with (output/'bader_labels.cif').open('w') as f:
        f.write('data_bader\n_symmetry_space_group_name_H-M \'P 1\'\n_symmetry_Int_Tables_number 1\n')
        for key,v in zip(('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma'),d.atoms.cell.cellpar()):
            f.write(f'_cell_{key} {v:.10f}\n')
        f.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_charge\n')
        for row,xyz in zip(rows,d.atoms.get_scaled_positions()):
            f.write(f"'{row['element']}{row['atom']}({row['net_charge_e']:+.4f})' {row['element']} "+' '.join(f'{x:.10f}' for x in xyz)+f" {row['net_charge_e']:.8f}\n")
    integral=float(d.values.sum()*d.atoms.get_volume()/d.values.size)
    assigned=sum(r['bader_electrons'] for r in rows)
    report={'method':'Henkelman near-grid','density':str(d.source),'density_kind':d.kind,'grid':list(d.values.shape),
        'integrated_electrons':integral,'assigned_electrons':assigned,'unassigned_or_vacuum_electrons':integral-assigned,
        'net_charge_definition':'pseudopotential ionic valence minus Bader electron population; positive = electron loss',
        'limitations':'Pseudopotential valence-density partition unless an all-electron reference was supplied. Check grid convergence and core-region sensitivity.',
        'reference':str(reference.source) if reference else None,'atoms':rows}
    (output/'bader_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    from charge_report import write_charge_report
    write_charge_report(d.atoms,rows,report,output)
    return report

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('folder');p.add_argument('--output');a=p.parse_args()
    out,m=batch_export(a.folder,a.output);print(out);print(f"{len(m['exports'])} grids; {len(m['errors'])} errors")
