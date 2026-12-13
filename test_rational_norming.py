from fractions import Fraction as F
from itertools import combinations
from rational_norming import check, _eval, _weights, _root_count, _product
import unittest


class Tests(unittest.TestCase):
    def test_sharp_quadratic(self):
        nodes=(0,F(1,2),1)
        # For 0<x<1/2 the peak polynomial is 1+2x-4x².
        self.assertTrue(check(nodes,2,F(5,4))[0])
        self.assertFalse(check(nodes,2,F(5,4)-F(1,10**45))[0])
        self.assertTrue(check(nodes,2,F(5,4)+F(1,10**45))[0])

    def test_affine(self):
        self.assertTrue(check([F(1,4),F(3,4)],1,2)[0])
        self.assertFalse(check([F(1,4),F(3,4)],1,F(199,100))[0])
        self.assertTrue(check([0,1],1,1)[0])
        self.assertTrue(check([F(3,4)],0,1)[0])

    def test_short(self):
        for nodes in [(0,), (1,), (0,F(1,2),1)]:
            ok,r=check(nodes,len(nodes),1000)
            self.assertFalse(ok)
            self.assertGreater(r[-1]["value"],0)
            self.assertTrue(all(_eval(r[-1]["polynomial"],x)==0 for x in nodes))

    def test_sturm(self):
        for roots in [(),(0,),(0,0),(0,0,1),(0,0,1,1,1),(1,2,3,4,5)]:
            self.assertEqual(_root_count(_product(map(F,roots)),F(-2),F(6)),len(set(roots)))

    def test_pivots_vs_exhaustive(self):
        E=tuple(F(i,29) for i in (1,3,7,12,13,23,25,27))
        steps=0
        tests=0
        for d in range(2,7):
            ok,rows=check(E,d,10**12)
            self.assertTrue(ok)
            for row in rows:
                steps+=row["pivots"]
                a,b=row["gap"]
                for j in (1,3,6):
                    u=((7-j)*a+j*b)/7
                    best=min(sum(map(abs,_weights(B,u))) for B in combinations(E,d+1))
                    self.assertEqual(_eval(row["polynomial"],u),best)
                    tests+=1
            ok,rows=check(E,d,F(1001,1000))
            self.assertFalse(ok)
            r=rows[-1]
            self.assertGreater(_eval(r["polynomial"],r["point"]),F(1001,1000))
            self.assertLessEqual(max(abs(_eval(r["polynomial"],x)) for x in E),1)
        self.assertGreater(steps,0)
        print('pivots:',steps,' exhaustive comparisons:',tests)

    def test_invalid(self):
        self.assertRaises(ValueError,check,[],1,2)
        self.assertRaises(TypeError,check,[0.1,1],2,2)


if __name__=="__main__":
    unittest.main()
