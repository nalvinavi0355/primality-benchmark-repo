import numpy as np
from sympy import factorint, isprime
dt = np.dtype([('n','<u4'),('phi','<u4'),('F','<u4'),('S','<u4'),
               ('omega','u1'),('sqfree','u1'),('carm','u1'),('pad','u1')])
a = np.memmap('data/census.bin', dtype=dt, mode='r')
n,phi,F,S = (a[k].astype(np.int64) for k in ('n','phi','F','S'))
om, carm = a['omega'], a['carm'].astype(bool)
rS = S/phi

print("=== composites with S/phi > 1/4 (Rabin's theorem excludes n=9 only) ===")
ex = np.where(rS > 0.25)[0]
for i in ex: print(f"  n={n[i]} phi={phi[i]} S={S[i]} ratio={rS[i]:.6g} factors={dict(factorint(int(n[i])))}")

print("\n=== all 91 composites attaining S/phi = 1/4 exactly ===")
eq = np.where(4*S == phi)[0]
print(f"count={len(eq)}")
pq = []
for i in eq:
    v = int(n[i]); f = factorint(v)
    ps = sorted(f)
    pq.append((v, ps, len(ps), bool(carm[i])))
two = [x for x in pq if x[2]==2]
three = [x for x in pq if x[2]==3]
print(f"omega=2: {len(two)}, omega=3: {len(three)}")
print("\nomega=2 cases -- testing the form n = p(2p-1):")
ok = all(q == 2*p-1 for v,(p,q),w,c in two)
print(f"  all of the form p(2p-1) with both prime: {ok}")
for v,(p,q),w,c in two[:8]: print(f"    {v} = {p}*{q}   (2p-1 = {2*p-1})")
print("\nomega=3 cases:")
for v,ps,w,c in three: print(f"    {v} = {'*'.join(map(str,ps))}   Carmichael={c}")
print("\nCarmichael numbers among the 91:", [v for v,ps,w,c in pq if c])
print("largest attaining n:", max(v for v,_,_,_ in pq))

print("\n=== worst Carmichael numbers by strong-liar density ===")
ci = np.where(carm)[0]; order = ci[np.argsort(-rS[ci])][:10]
for i in order:
    print(f"  n={n[i]:>9} S/phi={rS[i]:.6g}  S={S[i]:>7} phi={phi[i]:>9} factors={'*'.join(map(str,sorted(factorint(int(n[i])))))}")

print("\n=== largest gain from the square-root check (F/S) ===")
g = F/np.maximum(S,1); order = np.argsort(-g)[:8]
for i in order:
    print(f"  n={n[i]:>9} F={F[i]:>8} S={S[i]:>3} F/S={g[i]:>9.0f} phi={phi[i]:>9} factors={'*'.join(f'{p}^{e}' if e>1 else str(p) for p,e in sorted(factorint(int(n[i])).items()))}")

print("\n=== practical per-round rate over bases in [2, n-2] ===")
for target in [9, 15, 25, 91, 341, 561, 8911, 1729]:
    i = np.where(n==target)[0]
    if len(i)==0: continue
    i=i[0]
    print(f"  n={target:>5}: strong liars in [2,n-2] = {S[i]-2:>4}/{target-3:<5} = {(S[i]-2)/(target-3):.6g}   "
          f"Fermat liars = {F[i]-2}/{target-3} = {(F[i]-2)/(target-3):.6g}")
