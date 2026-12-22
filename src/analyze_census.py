import numpy as np, json
dt = np.dtype([('n','<u4'),('phi','<u4'),('F','<u4'),('S','<u4'),
               ('omega','u1'),('sqfree','u1'),('carm','u1'),('pad','u1')])
a = np.memmap('data/census.bin', dtype=dt, mode='r')
n, phi, F, S = a['n'].astype(np.int64), a['phi'].astype(np.int64), a['F'].astype(np.int64), a['S'].astype(np.int64)
om, sq, carm = a['omega'], a['sqfree'].astype(bool), a['carm'].astype(bool)
N = len(a); print(f"odd composites: {N:,}")

rS = S/phi          # strong-liar density among coprime bases (Rabin bound: <= 1/4)
rF = F/phi          # Fermat-liar density among coprime bases
out = {}
out['N'] = int(N); out['carmichael'] = int(carm.sum())
out['mean_rS'] = float(rS.mean()); out['median_rS'] = float(np.median(rS))
out['mean_rF'] = float(rF.mean()); out['median_rF'] = float(np.median(rF))
out['max_rS'] = float(rS.max()); out['max_rF'] = float(rF.max())
print(f"S/phi : mean {rS.mean():.6g}  median {np.median(rS):.6g}  max {rS.max():.6g}")
print(f"F/phi : mean {rF.mean():.6g}  median {np.median(rF):.6g}  max {rF.max():.6g}")

# how many attain the 1/4 bound exactly, and how close others get
eq = 4*S == phi
out['attain_quarter'] = int(eq.sum())
print(f"\nattain S/phi = 1/4 exactly: {eq.sum():,}  ({100*eq.sum()/N:.4f}%)")
for t in [0.25, 0.2, 0.1, 0.05, 0.01, 1e-3, 1e-4]:
    c = int((rS >= t).sum()); out[f'rS_ge_{t}'] = c
    print(f"  S/phi >= {t:<8g}: {c:>12,}  ({100*c/N:.4f}%)")

# the single most important practical number: P(random base is a strong liar)
print(f"\nS/phi quantiles: " + "  ".join(f"{q}%={np.quantile(rS,q/100):.3g}" for q in [50,90,99,99.9,99.99]))

# minimum witnesses: fraction of composites with S/phi below 1/4 by a wide margin
print(f"\nfraction with S/phi < 1/100 of the bound (<0.0025): {100*(rS<0.0025).mean():.3f}%")
print(f"fraction with S == 1 (only a=1 is a strong liar... check): {100*(S==1).mean():.4f}%")
print(f"min S: {S.min()}, count S<=2: {(S<=2).sum():,}")

# structure of the extremal set
ex = np.where(eq)[0]
print(f"\nextremal (S/phi=1/4) set: omega distribution {np.bincount(om[ex])}, squarefree {sq[ex].mean()*100:.1f}%")
print("first 12 extremal n:", n[ex][:12].tolist())

# by omega
print("\nby omega (number of distinct primes):")
rows=[]
for w in range(1, int(om.max())+1):
    m = om==w
    if m.sum()==0: continue
    rows.append(dict(omega=w, count=int(m.sum()), mean_rS=float(rS[m].mean()),
                     max_rS=float(rS[m].max()), mean_rF=float(rF[m].mean()), max_rF=float(rF[m].max()),
                     pct_attain=float(100*eq[m].mean())))
    print(f"  w={w}: n={m.sum():>11,}  mean S/phi={rS[m].mean():.5g}  max={rS[m].max():.5g}  "
          f"mean F/phi={rF[m].mean():.5g}  attain 1/4: {100*eq[m].mean():.4f}%")
out['by_omega']=rows

# squarefree vs not, carmichael
print("\nby class:")
cls={}
for name, m in [('squarefree', sq), ('not squarefree', ~sq), ('prime power', om==1), ('carmichael', carm)]:
    if m.sum()==0: continue
    cls[name]=dict(count=int(m.sum()), mean_rS=float(rS[m].mean()), max_rS=float(rS[m].max()),
                   mean_rF=float(rF[m].mean()), max_rF=float(rF[m].max()))
    print(f"  {name:<16} n={m.sum():>11,}  mean S/phi={rS[m].mean():.5g} max={rS[m].max():.5g}  "
          f"mean F/phi={rF[m].mean():.5g} max={rF[m].max():.5g}")
out['by_class']=cls

# the Fermat/strong gap: how much does the sqrt check buy?
gain = np.where(S>0, F/np.maximum(S,1), 0)
print(f"\nF/S ratio (gain from square-root check): mean {gain.mean():.4g} median {np.median(gain):.4g} max {gain.max():.6g}")
out['gain_mean']=float(gain.mean()); out['gain_median']=float(np.median(gain)); out['gain_max']=float(gain.max())
gi = int(np.argmax(gain)); print(f"  max gain at n={n[gi]} (F={F[gi]}, S={S[gi]}, phi={phi[gi]}, carm={bool(carm[gi])})")
out['gain_max_n']=int(n[gi])

# carmichael specifics
if carm.sum():
    print(f"\nCarmichael: mean S/phi={rS[carm].mean():.5g} max={rS[carm].max():.5g} min={rS[carm].min():.5g}")
    print(f"  all have F/phi == 1: {bool((rF[carm]==1).all())}")
    ci=np.where(carm)[0]; worst=ci[np.argmax(rS[ci])]
    print(f"  worst Carmichael n={n[worst]} S/phi={rS[worst]:.5g}")
    out['carm_mean_rS']=float(rS[carm].mean()); out['carm_max_rS']=float(rS[carm].max())
    out['carm_worst_n']=int(n[worst])
json.dump(out, open('data/stats.json','w'), indent=1)
print("\nsaved data/stats.json")
