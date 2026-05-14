"""Desktop interface for traceable density conversion and Bader analysis."""
from pathlib import Path
import shutil, sys
import json, os, queue, subprocess, threading, time, tkinter as tk
from tkinter import ttk, filedialog, messagebox
from density_core import batch_export, scan, read_xsd, read_cube_density, run_bader, ionic_charges, convert_castep, export_density, classify
from bader_package import prepare_packages, load_packages, run_packages
from plot_core import batch_publication, scan_plot_files
from density_core import backend_path

BASE=Path(__file__).resolve().parent
DEFAULT=Path.home()/'Documents'
VESTA=Path(os.environ.get('DFT_VESTA') or shutil.which('VESTA') or 'VESTA')
def open_path(path):
    if sys.platform == 'win32':
        os.startfile(path)
    else:
        subprocess.Popen(['open' if sys.platform == 'darwin' else 'xdg-open', str(path)])

class App(tk.Tk):
    def __init__(self):
        super().__init__();self.title('DFT Publication Studio | CASTEP • QuantumATK • VESTA');self.geometry('1160x830');self.minsize(940,700)
        self.events=queue.Queue();self.busy=False;self.last_output=None;self.exports=[]
        style=ttk.Style(self);style.theme_use('clam');style.configure('TFrame',background='#f4f6fa');style.configure('TLabel',background='#f4f6fa',font=('Segoe UI',10));style.configure('TButton',font=('Segoe UI',10),padding=7);style.configure('Title.TLabel',font=('Segoe UI',22,'bold'),foreground='#183858');style.configure('Treeview',rowheight=28,font=('Segoe UI',9));style.configure('TNotebook.Tab',padding=(16,9))
        top=ttk.Frame(self,padding=18);top.pack(fill='x');ttk.Label(top,text='DFT Publication Studio',style='Title.TLabel').pack(anchor='w')
        tabs=ttk.Notebook(self);tabs.pack(fill='both',expand=True,padx=18)
        self.convert=ttk.Frame(tabs,padding=16);self.raw=ttk.Frame(tabs,padding=16);self.bader=ttk.Frame(tabs,padding=16)
        self.package_tab=ttk.Frame(tabs,padding=16);self.plots=ttk.Frame(tabs,padding=16)
        tabs.add(self.plots,text='Publication plots');tabs.add(self.convert,text='Folder → VESTA');tabs.add(self.raw,text='Native CASTEP files');tabs.add(self.package_tab,text='Import Bader folder');tabs.add(self.bader,text='Manual Bader inputs')
        self.plot_folder=self.pathrow(self.plots,'Results folder',str(DEFAULT),directory=True)
        self.plot_output=self.pathrow(self.plots,'Output folder (optional)',directory=True)
        plot_controls=ttk.Frame(self.plots);plot_controls.pack(fill='x',pady=8)
        ttk.Label(plot_controls,text='Fermi level for band shift (eV, optional)').pack(side='left')
        self.plot_fermi=tk.StringVar();ttk.Entry(plot_controls,textvariable=self.plot_fermi,width=12).pack(side='left',padx=8)
        ttk.Label(plot_controls,text='Energy window min/max eV').pack(side='left',padx=(16,0))
        self.energy_min=tk.StringVar();self.energy_max=tk.StringVar()
        ttk.Entry(plot_controls,textvariable=self.energy_min,width=8).pack(side='left',padx=4);ttk.Entry(plot_controls,textvariable=self.energy_max,width=8).pack(side='left',padx=4)
        self.convert_vol=tk.BooleanVar(value=True);ttk.Checkbutton(self.plots,text='Also convert volumetric CDD/ELF/density grids to VESTA cube where supported',variable=self.convert_vol).pack(anchor='w',pady=4)
        plot_actions=ttk.Frame(self.plots);plot_actions.pack(fill='x',pady=10)
        ttk.Button(plot_actions,text='Scan files',command=self.scan_publication).pack(side='left')
        ttk.Button(plot_actions,text='Generate publication outputs',command=self.generate_publication).pack(side='left',padx=8)
        ttk.Button(plot_actions,text='Open output folder',command=self.open_output).pack(side='left')
        self.plot_table=ttk.Treeview(self.plots,columns=('file','type','status'),show='headings',height=13)
        for c,w in [('file',620),('type',120),('status',260)]:self.plot_table.heading(c,text=c.title());self.plot_table.column(c,width=w)
        self.plot_table.pack(fill='both',expand=True)
        ttk.Label(self.plots,text='Materials Studio .xcd charts are parsed directly for band structure, DOS and PDOS. Generic numeric tables use column 1 as x and later columns as plotted series. QuantumATK/HDF5 files are inspected for band/DOS-like numeric datasets, and the included QuantumATK bridge can be run with atkpython for native result objects. All parsed figures write CSV source data plus PNG, SVG and PDF.',wraplength=980).pack(anchor='w',pady=10)
        self.package_folder=self.pathrow(self.package_tab,'Bader input folder',directory=True)
        package_actions=ttk.Frame(self.package_tab);package_actions.pack(fill='x',pady=10)
        ttk.Button(package_actions,text='Import folder',command=self.import_package).pack(side='left')
        ttk.Button(package_actions,text='Calculate ready packages',command=self.calculate_packages).pack(side='left',padx=8)
        self.package_table=ttk.Treeview(self.package_tab,columns=('name','status','needs'),show='headings',height=9)
        for c,w in [('name',380),('status',90),('needs',460)]:self.package_table.heading(c,text=c.title());self.package_table.column(c,width=w)
        self.package_table.pack(fill='both',expand=True)
        ttk.Label(self.package_tab,text='Conversion creates Bader_inputs automatically. Import that folder once to load all calculations, or choose one calculation subfolder.\nReady folders contain total_density.cube, structure.cif, calculation.castep, ionic_valences.json and a checked manifest.\nEach run writes its own Results subfolder. Incomplete folders list the missing source data.',wraplength=940).pack(anchor='w',pady=12)
        self.folder=self.pathrow(self.convert,'Calculation folder',str(DEFAULT),directory=True)
        actions=ttk.Frame(self.convert);actions.pack(fill='x',pady=10)
        ttk.Button(actions,text='Inspect folder',command=self.inspect).pack(side='left');ttk.Button(actions,text='Convert folder',command=self.convert_all).pack(side='left',padx=8);ttk.Button(actions,text='Open output folder',command=self.open_output).pack(side='left')
        self.autobader=tk.BooleanVar(value=True);ttk.Checkbutton(self.convert,text='Also run Bader when total density and matching .castep ionic valences are available',variable=self.autobader).pack(anchor='w',pady=6)
        self.table=ttk.Treeview(self.convert,columns=('field','atoms','grid','status'),show='headings',height=9)
        for c,w in [('field',410),('atoms',65),('grid',150),('status',200)]:self.table.heading(c,text=c.title());self.table.column(c,width=w)
        self.table.pack(fill='both',expand=True)
        ttk.Label(self.convert,text='Cubes contain atoms and density in the same cell. Difference-from-atoms and difference-from-sets stay separate.',wraplength=940).pack(anchor='w',pady=8)
        ttk.Button(self.convert,text='Open selected cube in VESTA',command=self.open_vesta).pack(anchor='w')
        self.rawsource=self.pathrow(self.raw,'Density input')
        self.structure=self.pathrow(self.raw,'Matching structure (formatted density / .chdiff)')
        self.c2x=self.pathrow(self.raw,'c2x backend',backend_path('c2x'))
        self.diff=tk.BooleanVar();ttk.Checkbutton(self.raw,text='Extract CDD from matching .chdiff (for .check / .castep_bin)',variable=self.diff).pack(anchor='w',pady=8)
        ttk.Label(self.raw,text='Supports .check, .castep_bin, .den_fmt, .chdiff_fmt and .chdiff through c2x.\nFor formatted grids supply a matching .cell, .cif or .xsd. Binary .chdiff requires .cell or .check.\nDesktop installers include native c2x and Bader executables.',wraplength=920).pack(anchor='w',pady=12)
        ttk.Button(self.raw,text='Convert native CASTEP density',command=self.convert_raw).pack(anchor='w')
        self.total=self.pathrow(self.bader,'Total electron density (.cube / .xsd)')
        self.castep=self.pathrow(self.bader,'Matching .castep output (ionic valences)')
        self.reference=self.pathrow(self.bader,'Optional all-electron reference (.cube)')
        self.backend=self.pathrow(self.bader,'Henkelman Bader executable',backend_path('bader'))
        controls=ttk.Frame(self.bader);controls.pack(fill='x',pady=8)
        ttk.Label(controls,text='Input cube values:').pack(side='left');self.units=tk.StringVar(value='e/bohr^3');ttk.Combobox(controls,textvariable=self.units,values=['e/bohr^3','e/A^3'],state='readonly',width=14).pack(side='left',padx=8)
        ttk.Label(controls,text='WSL distribution:').pack(side='left',padx=12);self.distro=tk.StringVar(value='Ubuntu');ttk.Entry(controls,textvariable=self.distro,width=18).pack(side='left')
        self.confirm=tk.BooleanVar();ttk.Checkbutton(self.bader,text='The input is total electron density and matches this CASTEP calculation (not CDD or spin density).',variable=self.confirm).pack(anchor='w',pady=5)
        ttk.Label(self.bader,text='Net charge = pseudopotential ionic valence − Bader electrons. Positive means electron loss.\nCDD alone cannot define Bader atomic charges. Outputs: CSV, ACF.dat, report, and CIF with charge labels.\nA valence-only partition requires grid-convergence checks; an all-electron reference improves basin definition.',wraplength=930).pack(anchor='w',pady=8)
        ttk.Button(self.bader,text='Calculate Bader charges',command=self.bader_run).pack(anchor='w')
        bottom=ttk.Frame(self,padding=18);bottom.pack(fill='x');self.status=tk.StringVar(value='Ready');ttk.Label(bottom,textvariable=self.status).pack(anchor='w');self.progress=ttk.Progressbar(bottom,mode='indeterminate');self.progress.pack(fill='x',pady=5)
        self.log=tk.Text(bottom,height=6,bg='#10263b',fg='#dbe9f4',font=('Consolas',9),relief='flat',state='disabled');self.log.pack(fill='x')
        self.after(100,self.poll)
        existing=sorted((DEFAULT/'VESTA_exports').glob('*/manifest.json')) if DEFAULT.exists() else []
        if existing:
            try:self.converted((existing[-1].parent,json.loads(existing[-1].read_text())))
            except (ValueError,KeyError):pass
    def pathrow(self,parent,label,value='',directory=False):
        row=ttk.Frame(parent);row.pack(fill='x',pady=4);ttk.Label(row,text=label,width=45).pack(side='left');var=tk.StringVar(value=value);ttk.Entry(row,textvariable=var).pack(side='left',fill='x',expand=True)
        def choose():
            p=filedialog.askdirectory() if directory else filedialog.askopenfilename()
            if p:var.set(p)
        ttk.Button(row,text='Browse',command=choose).pack(side='left',padx=(8,0));return var
    def say(self,s):self.events.put(('log',str(s)))
    def work(self,fn,done):
        if self.busy:messagebox.showinfo('Working','Wait for the current operation to finish.');return
        self.busy=True;self.status.set('Working…');self.progress.start()
        def job():
            try:self.events.put(('done',(done,fn())))
            except Exception as e:self.events.put(('error',str(e)))
        threading.Thread(target=job,daemon=True).start()
    def poll(self):
        while not self.events.empty():
            what,data=self.events.get()
            if what=='log':self.log.configure(state='normal');self.log.insert('end',data+'\n');self.log.see('end');self.log.configure(state='disabled')
            else:
                self.busy=False;self.progress.stop()
                if what=='error':self.status.set('Operation needs attention');self.say(data);messagebox.showerror('Cannot complete operation',data)
                else:self.status.set('Complete');data[0](data[1])
        self.after(100,self.poll)
    def inspect(self):
        folder=Path(self.folder.get())
        if not folder.is_dir():messagebox.showerror('Folder missing','Choose an existing calculation folder.');return
        def run():
            rows=[]
            for p in scan(folder):
                if p.suffix.lower()=='.xsd':
                    try:
                        for d in read_xsd(p):rows.append((d.name,len(d.atoms),' × '.join(map(str,d.values.shape)),d.kind))
                    except Exception as e:self.say(f'{p.name}: {e}')
                elif p.suffix.lower() not in {'.cell'}:self.say('Native/external input: '+str(p))
            return rows
        def done(rows):
            self.table.delete(*self.table.get_children());self.exports=[]
            for row in rows:self.table.insert('','end',values=row)
            self.say(f'{len(rows)} embedded fields found. Total density is required for Bader analysis.')
        self.work(run,done)
    def converted(self,result):
        out,m=result;self.last_output=out;self.exports=m['exports'];self.table.delete(*self.table.get_children())
        for i,r in enumerate(self.exports):self.table.insert('','end',iid=str(i),values=(r['field'],r['atoms'],' × '.join(map(str,r['grid'])),'Verified cube + CIF'))
        self.say(f"Saved {len(self.exports)} grids to {out}; {len(m['errors'])} errors")
        self.status.set(f"Converted {len(self.exports)} grids • {len(m['errors'])} errors • "+m.get('bader_status','Bader not run'))
        if (Path(out)/'Bader_inputs').is_dir():self.package_folder.set(str(Path(out)/'Bader_inputs'))
    def scan_publication(self):
        folder=Path(self.plot_folder.get())
        if not folder.is_dir():messagebox.showerror('Folder missing','Choose an existing results folder.');return
        def done(files):
            self.plot_table.delete(*self.plot_table.get_children())
            for p in files:
                name=p.name.lower()
                typ='volumetric' if p.suffix.lower() in {'.xsd','.cube','.cub','.den_fmt','.chdiff_fmt','.check','.castep_bin','.chdiff'} else ('QuantumATK/HDF5' if p.suffix.lower() in {'.hdf5','.hdf','.nc','.nc4'} else '2D plot')
                self.plot_table.insert('','end',values=(str(p),typ,'found'))
            self.say(f'Found {len(files)} plot/volumetric candidates in {folder}')
        self.work(lambda:scan_plot_files(folder),done)
    def generate_publication(self):
        folder=Path(self.plot_folder.get())
        if not folder.is_dir():messagebox.showerror('Folder missing','Choose an existing results folder.');return
        output=Path(self.plot_output.get()) if self.plot_output.get() else None
        def number(text):
            return float(text) if text.strip() else None
        try:
            fermi=number(self.plot_fermi.get())
            lo=number(self.energy_min.get());hi=number(self.energy_max.get())
            window=(lo,hi) if lo is not None and hi is not None else None
        except ValueError:
            messagebox.showerror('Numeric setting','Fermi level and energy window must be numbers in eV.');return
        def done(result):
            out,m=result;self.last_output=out;self.plot_table.delete(*self.plot_table.get_children())
            for item in m['plots']:self.plot_table.insert('','end',values=(item['source'],item['kind'],'PNG + SVG + PDF + CSV'))
            if m.get('volumetric'):self.plot_table.insert('','end',values=(m['volumetric']['output'],'volumetric',f"{m['volumetric']['exports']} cube exports"))
            for err in m['errors']:self.say('Publication skip: '+err['source']+' — '+err['error'])
            self.status.set(f"Publication outputs: {len(m['plots'])} plots; {len(m['errors'])} skips")
            self.say('Publication output folder: '+str(out))
        convert_volumetric=self.convert_vol.get()
        self.work(lambda:batch_publication(folder,output,fermi,window,convert_volumetric,self.say),done)
    def convert_all(self):
        folder=Path(self.folder.get())
        if not folder.is_dir():messagebox.showerror('Folder missing','Choose an existing calculation folder.');return
        auto=self.autobader.get();self.work(lambda:batch_export(folder,log=self.say,auto_bader=auto),self.converted)
    def convert_raw(self):
        source=Path(self.rawsource.get());structure=self.structure.get() or None;backend=self.c2x.get();diff=self.diff.get();distro=self.distro.get()
        if not source.is_file():messagebox.showerror('Input missing','Choose a density file.');return
        out=source.parent/'VESTA_exports'/('native_'+time.strftime('%Y%m%d_%H%M%S'))
        def run():
            r=convert_castep(source,out,backend,structure,diff,distro)
            root,jobs=prepare_packages([r],out)
            return out,{'exports':[r],'errors':[],'bader_inputs':str(root),'bader_packages':jobs}
        self.work(run,self.converted)
    def import_package(self):
        folder=self.package_folder.get()
        def done(packages):
            self.package_table.delete(*self.package_table.get_children())
            for base,m in packages:self.package_table.insert('','end',values=(m['name'],m['status'],'; '.join(m['missing']) or 'All required inputs verified'))
            ready=sum(m['status']=='ready' for _,m in packages)
            self.say(f'Imported {len(packages)} Bader packages: {ready} ready, {len(packages)-ready} incomplete')
            for _,m in packages:
                for reason in m['missing']:self.say(m['name']+': '+reason)
        self.work(lambda:load_packages(folder),done)
    def calculate_packages(self):
        folder=self.package_folder.get();backend=self.backend.get();distro=self.distro.get()
        def done(results):
            self.package_table.delete(*self.package_table.get_children())
            for r in results:self.package_table.insert('','end',values=(r['name'],r['status'],r.get('output') or r.get('error') or '; '.join(r.get('missing',[]))))
            complete=[r for r in results if r['status']=='complete']
            if complete:self.last_output=Path(complete[-1]['output'])
            self.status.set(f'Bader: {len(complete)} completed; {sum(r["status"]=="incomplete" for r in results)} incomplete; {sum(r["status"]=="error" for r in results)} errors')
        self.work(lambda:run_packages(folder,backend,distro,self.say),done)
    def bader_run(self):
        if not self.confirm.get():messagebox.showerror('Identify density','Confirm that the input is total electron density and matches the CASTEP output.');return
        source=Path(self.total.get());castep=Path(self.castep.get());reference=self.reference.get();backend=self.backend.get();units=self.units.get();distro=self.distro.get()
        if not source.is_file() or not castep.is_file():messagebox.showerror('Input missing','Select the total-density file and matching .castep output.');return
        out=source.parent/'VESTA_exports'/('Bader_'+time.strftime('%Y%m%d_%H%M%S'))
        def run():
            if source.suffix.lower()=='.xsd':
                candidates=[d for d in read_xsd(source) if d.kind=='total']
                if len(candidates)!=1:raise ValueError(f'Expected exactly one total-density field; found {len(candidates)}. CDD fields cannot be used.')
                d=candidates[0]
            else:
                with source.open() as f:header=f.readline()
                if classify(header+' '+source.name) in {'CDD','spin/component'}:raise ValueError('This cube is identified as CDD or spin density. Select total electron density.')
                d=read_cube_density(source,'total',units)
            ref=read_cube_density(reference,'total',units) if reference else None
            return run_bader(d,out,backend,ionic_charges(castep),ref,distro)
        def done(report):
            self.last_output=out;self.say(f"Bader complete: {len(report['atoms'])} atoms; integrated {report['integrated_electrons']:.6f} e; assigned {report['assigned_electrons']:.6f} e");self.say('Results: '+str(out));messagebox.showinfo('Bader complete','Saved bader_charges.csv and bader_labels.cif in\n'+str(out))
        self.work(run,done)
    def open_output(self):
        p=self.last_output or Path(self.folder.get())/'VESTA_exports'
        if Path(p).exists():open_path(p)
    def open_vesta(self):
        selected=self.table.selection()
        if not self.exports or not selected:messagebox.showinfo('Select a cube','Convert the folder, then select an exported row.');return
        p=self.exports[int(selected[0])]['cube']
        if VESTA.is_file():subprocess.Popen([str(VESTA),p])
        else:open_path(p)

def main():
    if len(sys.argv)==3 and sys.argv[1]=='--verify-native':
        from native_check import verify
        verify(Path(sys.argv[2]))
        return
    App().mainloop()

if __name__=='__main__':main()
