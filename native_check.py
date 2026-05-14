"""Run a numerical installation check using only the installed application."""
from pathlib import Path
import json
import numpy as np
from ase import Atoms
from ase.io import write
from density_core import (Density, backend_path, run_backend, write_cube_density,
                          read_cube_density, convert_castep, run_bader)

def verify(directory):
    directory.mkdir(parents=True, exist_ok=False)
    atoms = Atoms('HH', positions=[[2.5,5,5],[7.5,5,5]], cell=[10]*3, pbc=True)
    grid = np.indices((40,40,40)).transpose(1,2,3,0)*0.25
    values = sum(np.exp(-np.sum(((grid-pos+5)%10-5)**2,axis=-1)/0.6) for pos in atoms.positions)
    values *= 2/(values.sum()*0.25**3)
    source = directory/'input.cube'
    write_cube_density(Density(atoms,values,np.zeros(3),'total density','total',source),source)
    write(directory/'input.cif',atoms)
    c2x = backend_path('c2x')
    run_backend(c2x,['-U','-c','-15','--denfmt','input.cube','input.den_fmt'],directory)
    result = convert_castep(directory/'input.den_fmt',directory/'converted',c2x,directory/'input.cif')
    density = read_cube_density(result['cube'],'total')
    np.testing.assert_allclose(density.values,values,atol=1e-8)
    np.testing.assert_allclose(density.atoms.positions,atoms.positions,atol=1e-8)
    report = run_bader(density,directory/'charges',backend_path('bader'),{'H':1})
    populations = [row['bader_electrons'] for row in report['atoms']]
    np.testing.assert_allclose(populations,[1,1],atol=1e-4)
    (directory/'passed.json').write_text(json.dumps({'electrons':populations,'grid':list(values.shape)}))
