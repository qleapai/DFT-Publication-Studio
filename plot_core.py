"""Publication plotting and source-data export for DFT post-processing files."""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import csv, json, math, re, time, xml.etree.ElementTree as ET
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import h5py
except Exception:  # pragma: no cover - optional import path
    h5py = None

from density_core import batch_export

PLOT_EXTS={'.xcd','.csv','.dat','.txt','.out','.outmol','.bands','.band','.dos','.pdos'}
HDF_EXTS={'.hdf5','.hdf','.nc','.nc4'}

@dataclass
class Series:
    name: str
    x: np.ndarray
    y: np.ndarray

@dataclass
class PlotData:
    source: Path
    kind: str
    title: str
    x_label: str
    y_label: str
    series: list[Series]

def slug(s):
    return re.sub(r'[^A-Za-z0-9._-]+','_',s).strip('_') or 'plot'

def infer_kind(path):
    name=Path(path).name.lower()
    if 'pdos' in name: return 'pdos'
    if 'dos' in name: return 'dos'
    if 'band' in name: return 'band'
    if 'elf' in name: return 'elf'
    if any(x in name for x in ('cdd','chdiff','density difference','difference')): return 'cdd'
    return 'curve'

def labels(kind):
    if kind=='band': return 'k-path distance (1/Angstrom, relative)', 'Energy (eV)'
    if kind in {'dos','pdos'}: return 'Energy (eV)', 'DOS (states/eV)'
    return 'x', 'y'

def read_xcd(path):
    path=Path(path)
    root=ET.parse(path).getroot()
    series=[]
    for elem in root.iter('SERIES_2D'):
        name=(elem.get('Name') or f'series {len(series)+1}').strip()
        pts=[]
        for p in elem.iter('POINT_2D'):
            xy=p.get('XY','').split(',')
            if len(xy)==2:
                try: pts.append((float(xy[0]),float(xy[1])))
                except ValueError: pass
        if pts:
            arr=np.asarray(pts,float)
            series.append(Series(name,arr[:,0],arr[:,1]))
    if not series: raise ValueError('No 2D series found in XCD chart')
    kind=infer_kind(path);xlab,ylab=labels(kind)
    return PlotData(path,kind,path.stem,xlab,ylab,series)

def read_numeric_table(path):
    path=Path(path)
    rows=[]
    for raw in path.read_text(errors='replace').splitlines():
        line=raw.strip()
        if not line or line.startswith(('#','!','%','@',';')): continue
        parts=re.split(r'[\s,;]+',line)
        nums=[]
        for part in parts:
            try: nums.append(float(part))
            except ValueError: pass
        if len(nums)>=2: rows.append(nums)
    if len(rows)<3: raise ValueError('No numeric table with at least two columns found')
    width=max(len(r) for r in rows)
    clean=np.array([r[:width] for r in rows if len(r)>=width],float)
    kind=infer_kind(path);xlab,ylab=labels(kind)
    series=[Series(f'col {i+1}',clean[:,0],clean[:,i]) for i in range(1,clean.shape[1])]
    return PlotData(path,kind,path.stem,xlab,ylab,series)

def read_hdf_numeric(path):
    if h5py is None: raise ValueError('h5py is not installed')
    path=Path(path);candidates=[]
    with h5py.File(path,'r') as f:
        def visit(name,obj):
            if not hasattr(obj,'shape') or obj.shape is None: return
            if len(obj.shape) not in (1,2): return
            lname=name.lower()
            score=sum(k in lname for k in ('energy','energies','dos','pdos','band','eigen','spectrum'))
            if score and np.prod(obj.shape) < 5_000_000:
                try: candidates.append((score,name,np.asarray(obj)))
                except Exception: pass
        f.visititems(visit)
    if not candidates: raise ValueError('No small band/DOS-like numeric datasets found')
    candidates.sort(key=lambda x:(-x[0],x[1]))
    arrs=[c for c in candidates if c[2].ndim==2 and min(c[2].shape)>=2]
    if arrs:
        _,name,arr=arrs[0]
        if arr.shape[0] < arr.shape[1]: arr=arr.T
        x=arr[:,0];series=[Series(f'{name} col {i+1}',x,arr[:,i]) for i in range(1,arr.shape[1])]
    else:
        _,name,y=candidates[0]
        x=np.arange(len(y),dtype=float);series=[Series(name,x,np.asarray(y,float))]
    kind=infer_kind(path);xlab,ylab=labels(kind)
    return PlotData(path,kind,path.stem,xlab,ylab,series)

def load_plot(path):
    path=Path(path);ext=path.suffix.lower()
    if ext=='.xcd': return read_xcd(path)
    if ext in HDF_EXTS: return read_hdf_numeric(path)
    return read_numeric_table(path)

def save_plot(plot, outdir, fermi=None, energy_window=None, dpi=600):
    outdir=Path(outdir);outdir.mkdir(parents=True,exist_ok=True)
    base=slug(plot.source.stem+'_'+plot.kind)
    csv_path=outdir/(base+'.csv')
    with csv_path.open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['series','x','y','x_unit','y_unit','source'])
        for s in plot.series:
            for x,y in zip(s.x,s.y): w.writerow([s.name,x,y-float(fermi) if fermi is not None and plot.kind=='band' else y,plot.x_label,plot.y_label,str(plot.source)])
    plt.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','font.size':7,'axes.linewidth':0.8,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(6/2.54,4.5/2.54),constrained_layout=True)
    palette=['#1f4e79','#c44e52','#2ca02c','#9467bd','#8c564b','#17becf','#111111']
    for i,s in enumerate(plot.series):
        y=s.y.copy()
        if fermi is not None and plot.kind=='band': y=y-float(fermi)
        ax.plot(s.x,y,lw=1.05,color=palette[i%len(palette)],label=s.name if len(plot.series)<=8 else None)
    if plot.kind=='band':
        ax.axhline(0 if fermi is not None else 0,color='0.45',lw=.7,ls='--')
    if energy_window and plot.kind in {'band','dos','pdos'}:
        lo,hi=energy_window
        (ax.set_ylim if plot.kind=='band' else ax.set_xlim)(float(lo),float(hi))
    ax.set_xlabel(plot.x_label);ax.set_ylabel('Energy - $E_F$ (eV)' if fermi is not None and plot.kind=='band' else plot.y_label)
    
    ax.minorticks_off()
    ax.tick_params(direction='out',top=False,right=False,width=.8,length=3)
    if len(plot.series)<=8: ax.legend(frameon=False,fontsize=6,loc='best')
    outputs={'csv':str(csv_path)}
    for ext in ('png','svg','pdf'):
        p=outdir/(base+'.'+ext);fig.savefig(p,dpi=dpi);outputs[ext]=str(p)
    plt.close(fig)
    meta={'source':str(plot.source),'kind':plot.kind,'series':[s.name for s in plot.series],
          'x_label':plot.x_label,'y_label':plot.y_label,'outputs':outputs,'fermi_eV':fermi,
          'note':'Generated from real parsed data. Energies are labelled in eV; lengths and grid-derived volumetric metadata use Angstrom conventions.'}
    (outdir/(base+'.json')).write_text(json.dumps(meta,indent=2),encoding='utf-8')
    return meta

def scan_plot_files(folder):
    folder=Path(folder)
    exts=PLOT_EXTS|HDF_EXTS|{'.xsd','.cube','.cub','.den_fmt','.chdiff_fmt','.check','.castep_bin','.chdiff'}
    return sorted(p for p in folder.rglob('*') if p.is_file() and p.suffix.lower() in exts and 'Publication_outputs' not in p.parts and 'VESTA_exports' not in p.parts)

def batch_publication(folder, output=None, fermi=None, energy_window=None, convert_volumetric=True, log=print):
    folder=Path(folder);output=Path(output) if output else folder/'Publication_outputs'/time.strftime('%Y%m%d_%H%M%S')
    plots_dir=output/'plots';vol_dir=output/'volumetric';plots_dir.mkdir(parents=True,exist_ok=True)
    results=[];errors=[];files=scan_plot_files(folder)
    for p in files:
        if p.suffix.lower() in PLOT_EXTS|HDF_EXTS:
            try:
                meta=save_plot(load_plot(p),plots_dir/p.relative_to(folder).parent/p.suffix.lstrip('.'),fermi,energy_window);results.append(meta);log('Plotted '+str(p.name))
            except Exception as e:
                errors.append({'source':str(p),'error':str(e)});log(f'PLOT SKIP {p.name}: {e}')
    volumetric=None
    if convert_volumetric:
        try:
            volumetric_out,manifest=batch_export(folder,vol_dir,log=log,auto_bader=False)
            volumetric={'output':str(volumetric_out),'exports':len(manifest['exports']),'errors':manifest['errors']}
        except Exception as e:
            errors.append({'source':str(folder),'error':'volumetric conversion: '+str(e)})
    manifest={'folder':str(folder),'output':str(output),'plots':results,'volumetric':volumetric,'errors':errors,
              'units':'Electronic energies in eV; structures and volumetric cells in Angstrom; cube density values in e/bohr^3 for VESTA compatibility.'}
    (output/'publication_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    return output,manifest
