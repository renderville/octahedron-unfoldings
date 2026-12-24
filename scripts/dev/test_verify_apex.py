"""Negative controls and exact algebra checks for the standalone verifier."""
import unittest
import verify_apex as proof


class CertificateTests(unittest.TestCase):
    def test_cover(self):
        rows = []
        for region,(width,lo,hi) in proof.domains.items():
            n = 8 if region=='core' else 1
            b = 2 if region=='band' else proof.L//(hi-lo)
            for x in range(width*n//proof.L):
                for y in range(width*n//proof.L):
                    for z in range(lo*b//proof.L,hi*b//proof.L):
                        rows.append((region,(x,y,n,z,b),None,None))
        proof.cover(rows)
        with self.assertRaises(AssertionError):
            proof.cover(rows[:-1])
        core = [i for i,row in enumerate(rows) if row[0]=='core']
        rows[core[0]] = rows[core[1]]  # volume unchanged
        with self.assertRaises(AssertionError):
            proof.cover(rows)

    def test_support(self):
        def run(line):
            row = ('band',(1,1,4,-1,4),line,['direct']*3)
            return proof.check(((1,'012',6),[row]))
        self.assertEqual(run(2),1)
        with self.assertRaises(AssertionError):
            run(3)

    def test_seam(self):
        arr = proof.prepare(proof.one-2*proof.t)
        cell = (0,0,2,0,2)
        self.assertTrue(proof.positive(arr,None,cell,strict=False))
        self.assertFalse(proof.positive(arr,None,cell))
        self.assertTrue(proof.positive(proof.prepare(proof.one-proof.t),None,(0,0,1,0,2)))

    def test_division(self):
        e = proof.t*proof.roots[2]-proof.d*proof.v
        for sign in (-1,1):
            p = proof.one+sign*proof.d
            self.assertEqual(proof.strip(p*p*e,sign),e)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    unittest.main()
