"""Review challenge 2: A7 unchanged except the K-test level ALPHA and bootstrap size B (env A7_ALPHA, A7_B). usage: python3 a7alpha.py <W> <eps>"""
import sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261215/m1')
import m1
A = m1.A
A.ALPHA = float(os.environ['A7_ALPHA']); A.B = int(os.environ['A7_B'])
if __name__ == '__main__':
    import time
    t = time.time(); r = A.run(sys.argv[1], float(sys.argv[2]))
    print(sys.argv[1], *r, f'{time.time() - t:.1f}s', flush=True)
