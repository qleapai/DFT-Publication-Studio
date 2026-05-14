"""Portable, validated Bader input folders produced during density conversion."""
from pathlib import Path
import csv, hashlib, json, shutil, time
import numpy as np
from density_core import ionic_charges, read_cube_density, run_bader, slug

def digest(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def prepare_packages(reports, output):
    root=Path(output)/'Bader_inputs';root.mkdir(parents=True,exist_ok=True)
    groups={}
    for r in reports:groups.setdefault(str(Path(r['source']).with_suffix('')),[]).append(r)
    jobs=[]
    for key,group in groups.items():
        totals=[r for r in group if r['kind']=='total']
        for number,total in enumerate(totals or [None],1):
            source=Path(group[0]['source']);tag=hashlib.sha256(key.encode()).hexdigest()[:8]
            name=slug(source.parent.name+'__'+source.stem)+f'_{tag}_{number}'
            folder=root/name
            if folder.exists():
                folder=root/(name+'_'+str(time.time_ns()))
                name=folder.name
            folder.mkdir(exist_ok=False)
            hashes={};files={};missing=[]
            def copy(src,name):
                shutil.copy2(src,folder/name);hashes[name]=digest(folder/name);return name
            files['structure']=copy((total or group[0])['structure'],'structure.cif')
            index_source=(total or group[0]).get('atom_index_file')
            if index_source:
                files['atom_index']=copy(index_source,'atom_index.csv')
            else:
                (folder/'atom_index.csv').write_text(atom_index_csv((total or group[0]).get('atom_index',[])),encoding='utf-8')
                hashes['atom_index.csv']=digest(folder/'atom_index.csv');files['atom_index']='atom_index.csv'
            files['cdd']=[]
            for i,r in enumerate(group):
                if r['kind']=='CDD':files['cdd'].append(copy(r['cube'],f'CDD_{i+1}_{slug(r["field"])}.cube'))
            if total:
                files['density']=copy(total['cube'],'total_density.cube')
                d=read_cube_density(folder/files['density'],'total')
                if d.values.min() < -max(1e-8,d.values.max()*1e-7):missing.append('Total density has significant negative values; verify the source density.')
            else:missing.append('Total electron density is missing. Retrieve a matching .check, .castep_bin, .den_fmt or total-density XSD and reconvert. CDD cannot reconstruct it.')
            castep=source.with_suffix('.castep');valences={}
            if castep.exists():
                files['castep']=copy(castep,'calculation.castep')
                try:valences=ionic_charges(castep)
                except ValueError as e:missing.append(str(e))
            else:missing.append('Matching .castep output containing pseudopotential ionic charges is missing.')
            if valences:
                (folder/'ionic_valences.json').write_text(json.dumps(valences,indent=2),encoding='utf-8')
                hashes['ionic_valences.json']=digest(folder/'ionic_valences.json');files['valences']='ionic_valences.json'
                if total:
                    absent=set(d.atoms.get_chemical_symbols())-set(valences)
                    if absent:missing.append('Missing ionic valences for '+', '.join(sorted(absent)))
            param=source.with_suffix('.param')
            if param.exists():files['parameters']=copy(param,'calculation.param')
            manifest={'schema':'castep-bader-package-v1','name':name,'source':str(source),'status':'incomplete' if missing else 'ready',
                      'density_kind':'total' if total else None,'density_units':'e/bohr^3','files':files,'sha256':hashes,'missing':missing}
            (folder/'bader_input.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
            (folder/'README.txt').write_text('Import this folder or its parent Bader_inputs in CASTEP Density Studio.\nStatus: '+manifest['status']+'\n'+
                '\n'.join(missing)+'\n\nAll paths are relative: the complete folder can be moved.\nCDD files are provided only for visualization, not Bader partitioning.\nResults are saved in a new Results subfolder per run.\n',encoding='utf-8')
            jobs.append({'name':name,'manifest':name+'/bader_input.json','status':manifest['status'],'missing':missing})
    (root/'bader_index.json').write_text(json.dumps({'schema':'castep-bader-index-v1','jobs':jobs},indent=2),encoding='utf-8')
    return root,jobs

def atom_index_csv(rows):
    keys=['atom','label','element','source_user_id','source_xsd_id','x_A','y_A','z_A']
    lines=[','.join(keys)]
    for row in rows:
        lines.append(','.join(str(row.get(k,'')) for k in keys))
    return '\n'.join(lines)+'\n'

def local_path(folder,value):
    p=(folder/value).resolve()
    if not p.is_relative_to(folder.resolve()):raise ValueError('Package path escapes its folder')
    return p

def load_packages(folder):
    folder=Path(folder).resolve()
    if (folder/'bader_input.json').exists():paths=[folder/'bader_input.json']
    elif (folder/'bader_index.json').exists():
        index=json.loads((folder/'bader_index.json').read_text())
        if index.get('schema')!='castep-bader-index-v1':raise ValueError('Unsupported Bader index')
        paths=[local_path(folder,j['manifest']) for j in index['jobs']]
    elif (folder/'Bader_inputs').is_dir():return load_packages(folder/'Bader_inputs')
    else:raise ValueError('Select Bader_inputs, one of its calculation folders, or the conversion output folder.')
    result=[]
    for p in paths:
        m=json.loads(p.read_text());base=p.parent
        if m.get('schema')!='castep-bader-package-v1':raise ValueError('Unsupported Bader package')
        for name,expected in m['sha256'].items():
            target=local_path(base,name)
            if not target.is_file() or digest(target)!=expected:raise ValueError('Missing or changed package file: '+str(target)+'. Reconvert the source to rebuild the package.')
        for value in m['files'].values():
            for name in value if isinstance(value,list) else [value]:
                if name not in m['sha256']:raise ValueError('Unverified package file: '+name)
        if 'atom_index' in m['files']:
            mapping=load_atom_index(local_path(base,m['files']['atom_index']))
            if not mapping:raise ValueError('Atom index table is empty')
        if m['status']=='ready':
            if m['density_kind']!='total' or m['density_units']!='e/bohr^3':raise ValueError('Package does not identify a standard total-density cube')
            for key in ['density','valences','castep','structure','atom_index']:
                if key not in m['files']:raise ValueError('Ready package is missing '+key)
            valences=json.loads(local_path(base,m['files']['valences']).read_text())
            if valences!=ionic_charges(local_path(base,m['files']['castep'])):raise ValueError('Ionic valences disagree with CASTEP output')
        result.append((base,m))
    return result

def run_packages(folder,backend,distro='Ubuntu',log=print):
    results=[]
    for base,m in load_packages(folder):
        if m['status']!='ready':
            log(m['name']+': incomplete — '+'; '.join(m['missing']))
            results.append({'name':m['name'],'status':'incomplete','missing':m['missing']});continue
        try:
            d=read_cube_density(local_path(base,m['files']['density']),'total')
            with local_path(base,m['files']['density']).open() as f:header=f.readline().lower()
            if any(x in header for x in ['difference','chdiff','cdd','spin']):raise ValueError('Density header identifies CDD/spin rather than total density')
            valences=json.loads(local_path(base,m['files']['valences']).read_text())
            mapping=load_atom_index(local_path(base,m['files']['atom_index']))
            out=base/'Results'/time.strftime('%Y%m%d_%H%M%S')
            if out.exists():out=out.with_name(out.name+'_'+str(time.time_ns()))
            report=run_bader(d,out,backend,valences,distro=distro,mapping=mapping)
            results.append({'name':m['name'],'status':'complete','output':str(out),'assigned_electrons':report['assigned_electrons']})
            log('Bader complete: '+str(out))
        except Exception as e:
            results.append({'name':m['name'],'status':'error','error':str(e)});log(m['name']+': '+str(e))
    return results

def load_atom_index(path):
    rows=[]
    with Path(path).open(newline='',encoding='utf-8') as f:
        for row in csv.DictReader(f):
            rows.append(dict(atom=int(row['atom']),label=row['label'],element=row['element'],
                source_user_id=row.get('source_user_id',''),source_xsd_id=row.get('source_xsd_id',''),
                x_A=float(row['x_A']),y_A=float(row['y_A']),z_A=float(row['z_A'])))
    return rows
