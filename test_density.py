"""Numerical regression tests; synthetic fixtures are NOT project results."""
import tempfile, unittest
import json, shutil
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import write
from density_core import Density, write_cube_density, read_cube_density, run_bader, read_xsd, convert_castep, run_backend
from density_core import export_density
from bader_package import prepare_packages, load_packages, run_packages
from charge_report import write_charge_report
from plot_core import load_plot, save_plot, batch_publication

BASE=Path(__file__).parent.resolve()

class DensityTests(unittest.TestCase):
    def test_skew_cell_order_units_origin(self):
        a=Atoms('CH',positions=[[.2,.3,.4],[1,2,3]],cell=[[4,0,0],[1,5,0],[.3,.5,6]],pbc=True)
        values=np.arange(3*4*5).reshape(3,4,5)/10-3
        d=Density(a,values,np.array([.1,.2,.3]),'Test difference','CDD',Path(__file__))
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'test.cube';write_cube_density(d,p);q=read_cube_density(p)
            np.testing.assert_allclose(q.values,values,atol=1e-9)
            np.testing.assert_allclose(q.atoms.positions,a.positions,atol=1e-9)
            np.testing.assert_allclose(q.atoms.cell,a.cell,atol=1e-9)
            np.testing.assert_allclose(q.origin,d.origin,atol=1e-9)
    def test_bader_rejects_difference(self):
        d=Density(Atoms('H',cell=[4,4,4],pbc=True),np.ones((4,4,4)),np.zeros(3),'CDD','CDD',Path(__file__))
        with self.assertRaisesRegex(ValueError,'total electron'):
            run_bader(d,BASE/'never_created',BASE/'vendor/bader-src/bader',{'H':1})
    def test_native_xsd_probes(self):
        source=Path(__import__('os').getenv('DFT_TEST_XSD','missing.xsd'))
        if not source.exists():self.skipTest('Project not on this machine')
        d=read_xsd(source)[0]
        points={(0,0,0):.000194546300917864,(1,0,0):.000420297088567168,(0,1,0):-.0000814463710412383,(0,0,1):-.00031553881126456,(11,17,23):.000141017793794163}
        for p,v in points.items():self.assertAlmostEqual(d.values[p],v,places=10)
        self.assertEqual(len(d.atoms),65)
    @unittest.skipUnless(__import__("os").getenv("DFT_BADER"), "optional Bader executable")
    def test_real_bader_backend_symmetric_fixture(self):
        a=Atoms('HH',positions=[[2.5,5,5],[7.5,5,5]],cell=[10,10,10],pbc=True)
        a.new_array('source_user_id',np.array(['101','102']))
        a.new_array('source_xsd_id',np.array(['A1','A2']))
        grid=np.indices((40,40,40)).transpose(1,2,3,0)*.25
        density=np.zeros((40,40,40))
        for xyz in a.positions:
            delta=(grid-xyz+5)%10-5
            density+=np.exp(-np.sum(delta**2,axis=-1)/.6)
        density*=2/(density.sum()*.25**3)
        d=Density(a,density,np.zeros(3),'synthetic total density','total',Path(__file__))
        with tempfile.TemporaryDirectory(dir=BASE,prefix='test_fixture_') as tmp:
            report=run_bader(d,Path(tmp)/'results',BASE/'vendor/bader-src/bader',{'H':1})
            self.assertAlmostEqual(report['assigned_electrons'],2,places=4)
            for atom in report['atoms']:self.assertAlmostEqual(atom['bader_electrons'],1,places=4)
            # Exercise the portable folder -> actual Bader workflow as well.
            source=Path(tmp)/'fixture.xsd';source.write_text('Synthetic test provenance only')
            source.with_suffix('.castep').write_text('Element: H Ionic charge: 1.00')
            d.source=source;r=export_density(d,Path(tmp)/'converted')
            root,jobs=prepare_packages([r],Path(tmp)/'converted')
            self.assertEqual(jobs[0]['status'],'ready')
            moved=Path(tmp)/'moved';shutil.move(str(root),moved)
            outcomes=run_packages(moved,BASE/'vendor/bader-src/bader',log=lambda _:None)
            self.assertEqual(outcomes[0]['status'],'complete')
            self.assertAlmostEqual(outcomes[0]['assigned_electrons'],2,places=4)
            output=Path(outcomes[0]['output'])
            atom_index=(output/'atom_index.csv').read_text()
            self.assertIn('101,A1',atom_index)
            self.assertTrue((output/'BADER_REPORT.html').exists())
            package=load_packages(moved)[0][0]
            (package/'total_density.cube').write_text('changed')
            with self.assertRaisesRegex(ValueError,'changed package file'):load_packages(moved)
    def test_cdd_package_is_incomplete_and_not_executed(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp);source=tmp/'input.xsd';source.write_text('Synthetic test provenance')
            source.with_suffix('.castep').write_text('Element: H Ionic charge: 1.00')
            d=Density(Atoms('H',cell=[4,4,4],pbc=True),np.zeros((4,4,4)),np.zeros(3),'density difference','CDD',source)
            r=export_density(d,tmp/'converted');root,jobs=prepare_packages([r],tmp/'converted')
            self.assertEqual(jobs[0]['status'],'incomplete')
            package,m=load_packages(root)[0]
            self.assertFalse((package/'total_density.cube').exists())
            self.assertTrue((package/'ionic_valences.json').exists())
            self.assertEqual(run_packages(root,'no-backend-needed',log=lambda _:None)[0]['status'],'incomplete')
            self.assertFalse((package/'Results').exists())
    def test_charge_report_identifies_polarity_without_pair_transfer(self):
        a=Atoms('CO',positions=[[0,0,0],[1.15,0,0]],cell=[8,8,8],pbc=True)
        rows=[
            dict(atom=1,label='C1',element='C',source_user_id='7',source_xsd_id='Csrc',x_A=0.0,y_A=0.0,z_A=0.0,ionic_valence_e=4,bader_electrons=3.75,net_charge_e=.25),
            dict(atom=2,label='O2',element='O',source_user_id='8',source_xsd_id='Osrc',x_A=1.15,y_A=0.0,z_A=0.0,ionic_valence_e=6,bader_electrons=6.25,net_charge_e=-.25)]
        report={'limitations':'Synthetic reporting fixture only.'}
        with tempfile.TemporaryDirectory() as tmp:
            write_charge_report(a,rows,report,Path(tmp))
            text=(Path(tmp)/'BADER_REPORT.md').read_text()
            self.assertIn('C1 -> O2', (Path(tmp)/'neighbor_charge_polarity.csv').read_text())
            self.assertIn('not pairwise transfer', text.lower())
            self.assertEqual(rows[0]['role'],'donor-like / electron-depleted')
            self.assertEqual(rows[1]['role'],'acceptor-like / electron-enriched')
    @unittest.skipUnless(__import__("os").getenv("DFT_C2X"), "optional c2x executable")
    def test_c2x_formatted_conversion_units(self):
        a=Atoms('H',positions=[[1,2,3]],cell=[4,5,6],pbc=True)
        values=np.arange(4*5*6).reshape(4,5,6)/1000
        d=Density(a,values,np.zeros(3),'test density','total',Path(__file__))
        with tempfile.TemporaryDirectory(dir=BASE,prefix='test_c2x_') as tmp:
            tmp=Path(tmp);write_cube_density(d,tmp/'test.cube');write(tmp/'atoms.cif',a)
            run_backend(BASE/'vendor/c2x',['-U','-c','-15','--denfmt','test.cube','test.den_fmt'],tmp)
            report=convert_castep(tmp/'test.den_fmt',tmp/'converted',BASE/'vendor/c2x',tmp/'atoms.cif')
            q=read_cube_density(report['cube'])
            np.testing.assert_allclose(q.values,values,atol=1e-8)
            np.testing.assert_allclose(q.atoms.positions,a.positions,atol=1e-8)
    def test_materials_studio_xcd_publication_plot(self):
        source=Path(__import__('os').getenv('DFT_TEST_XCD','missing.xcd'))
        if not source.exists():self.skipTest('Project not on this machine')
        plot=load_plot(source)
        self.assertEqual(plot.kind,'pdos')
        self.assertGreater(len(plot.series),0)
        with tempfile.TemporaryDirectory() as tmp:
            meta=save_plot(plot,Path(tmp))
            for key in ['csv','png','svg','pdf']:self.assertTrue(Path(meta['outputs'][key]).exists())
            self.assertIn('Energy (eV)',Path(meta['outputs']['csv']).read_text())
    def test_numeric_band_table_publication_batch(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp);p=tmp/'sample_band.dat'
            p.write_text('0 -1 1\n1 -0.5 1.2\n2 0.2 1.5\n',encoding='utf-8')
            out,manifest=batch_publication(tmp,convert_volumetric=False,log=lambda _:None)
            self.assertEqual(len(manifest['plots']),1)
            self.assertEqual(manifest['plots'][0]['kind'],'band')
            self.assertTrue(Path(manifest['plots'][0]['outputs']['svg']).exists())

if __name__=='__main__':unittest.main(verbosity=2)
