import unittest
import numpy as np

from scripts.missions import run_psyche_launch_modes as launch


class StowedModelTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = launch.load()
        cls.model = launch.build(cls.data,2)
        cls.res = launch.independent(cls.model)

    def test_mass_and_locks(self):
        self.assertAlmostEqual(self.model['kg'],2085.336021,places=5)
        self.assertEqual(len([k for k,_,_ in self.model['terms'] if k=='locks']),24)
        self.assertEqual(len(self.model['feet']),4)
        np.testing.assert_allclose(self.model['cg']*1000,self.data[2]['total_cg_mm'],atol=1e-6)

    def test_rigid_motion_only_strains_interface(self):
        for vec in np.eye(6):
            u,w = vec[:3],vec[3:]
            q = np.hstack([np.r_[u+np.cross(w,p),w] for p in self.model['origins']])
            for key,_,du in self.model['terms']:
                if key!='base':
                    self.assertLess(abs(du@q),1e-10)

    def test_cantilever_static_flexibility(self):
        model = launch.build(self.data,2,clamp=True)
        n = 6*(len(model['names'])-5)
        K = sum(k*np.outer(v[:n],v[:n]) for key,k,v in model['terms'] if key=='frame')
        tip = np.linalg.inv(K)[-6:,-6:]
        L = self.data[3]['web_height_m']
        r = model['rigidity']
        for j,ga,ei in [(0,'GAx','EIy'),(1,'GAy','EIx')]:
            self.assertAlmostEqual(tip[j,j]/(L/r[ga]+L**3/(3*r[ei])),1,places=8)
        self.assertAlmostEqual(tip[2,2]*r['EA']/L,1,places=8)

    def test_modal_mass_and_residual(self):
        np.testing.assert_allclose(self.res['part'].sum(0),1,atol=1e-7)
        self.assertLess(self.res['err'],1e-7)
        self.assertGreater(self.res['freq'][0],0)

    def test_flexible_interface_and_refinement(self):
        fixed = launch.independent(launch.build(self.data,2,clamp=True))
        fine = launch.independent(launch.build(self.data,4))
        self.assertGreater(fixed['freq'][0],self.res['freq'][0])
        self.assertLess(max(abs(fine['freq'][:5]/self.res['freq'][:5]-1)),.002)

