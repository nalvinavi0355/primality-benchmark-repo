"""Reproduces every table in the paper from the measured data in data/.

The trial-division cost and survival fraction both come from data/tdsweep.csv,
so that one consistent measurement backs every figure in the paper.
"""
import csv, math
import numpy as np

ops = {}
for r in csv.DictReader(open('data/ops3.csv')):
    ops[(r['test'], int(r['bits']), r['input_class'])] = float(r['median_ms'])
sweep = {}
for r in csv.DictReader(open('data/tdsweep.csv')):
    sweep[(int(r['bits']), int(r['limit']))] = (float(r['mean_td_ms_per_candidate']),
                                                float(r['survival_fraction']))
cand = {int(r['bits']): r for r in csv.DictReader(open('data/candidates.csv'))}

SIZES = [512, 1024, 1536, 2048]
LIMS  = [100, 300, 1000, 3000, 10000, 30000, 100000, 200000]
FIPS  = {512: 5, 1024: 4, 1536: 3, 2048: 2}     # Table B.1; 512 has no row (assumed)

def model(b, L, k, lucas=False):
    """Expected ms to generate one b-bit prime."""
    C = b * math.log(2) / 2                      # expected candidates (theory)
    td, s = sweep[(b, L)]
    return (C * td
            + max(C * s - 1, 0) * ops[('miller_rabin', b, 'composite')]
            + k * ops[('miller_rabin', b, 'prime')]
            + (ops[('strong_lucas', b, 'prime')] if lucas else 0.0))

def rule(t): print(f"\n{t}\n" + "-" * len(t))

rule("Table 1  per-round cost (ms), interleaved measurement")
print(f"{'bits':>5} {'Fermat':>9} {'MR':>9} {'MR/Ferm':>8} {'SolStras':>9} {'SS/MR':>7} "
      f"{'sLucas':>9} {'Luc/MR':>7} {'BPSW':>9} {'BPSW/MR':>8}")
for b in SIZES:
    f = ops[('fermat', b, 'prime')]; m = ops[('miller_rabin', b, 'prime')]
    s = ops[('solovay_strassen', b, 'prime')]; l = ops[('strong_lucas', b, 'prime')]
    p = ops[('bpsw', b, 'prime')]
    print(f"{b:>5} {f:>9.4f} {m:>9.4f} {m/f:>8.2f} {s:>9.4f} {s/m:>7.3f} "
          f"{l:>9.4f} {l/m:>7.2f} {p:>9.4f} {p/m:>8.2f}")

rule("Table 2  scaling of one modular exponentiation")
prev = None
for b in SIZES:
    m = ops[('miller_rabin', b, 'prime')]
    if prev:
        print(f"  {prev[0]:>4} -> {b:<4} bits: measured {m/prev[1]:.2f}x   cubic predicts {(b/prev[0])**3:.2f}x")
    prev = (b, m)

rule("Model validation against measured end-to-end generation")
val = []
for r in csv.DictReader(open('data/keygen.csv')):
    b, L, k = int(r['bits']), int(r['td_limit']), int(r['rounds'])
    if L == 0 or b not in (1024, 1536, 2048):
        continue
    mod = model(b, L, k, r['policy'] == 'mr_then_lucas')
    meas = float(r['mean_td_ms']) + float(r['mean_strong_ms'])
    val.append(mod / meas)
print(f"  n={len(val)}  median ratio {np.median(val):.3f}  IQR {np.percentile(val,25):.2f}-{np.percentile(val,75):.2f}")
print("  (end-to-end counts carry ~10-15% sampling error; the model uses theory-exact candidate counts)")

rule("Table 3  where generation time is spent (FIPS rounds, limit 1e5)")
print(f"{'bits':>5} {'trial div':>10} {'rejecting':>10} {'final k':>9} {'total ms':>9}")
for b in SIZES:
    C = b*math.log(2)/2; td, s = sweep[(b, 100000)]; k = FIPS[b]
    a = C*td; rj = max(C*s-1, 0)*ops[('miller_rabin', b, 'composite')]
    fi = k*ops[('miller_rabin', b, 'prime')]; t = a+rj+fi
    print(f"{b:>5} {100*a/t:>9.1f}% {100*rj/t:>9.1f}% {100*fi/t:>8.1f}% {t:>9.1f}")

rule("Table 4  cost of assurance policies (ms per prime, limit 1e5)")
hdr = ['k=1', 'FIPS min', 'FIPS+Lucas', 'k=10', 'k=50', 'k=1+Lucas']
print(f"{'bits':>5} {'RSA':>6} {'k':>2} | " + "  ".join(f"{h:>10}" for h in hdr))
for b in SIZES:
    k = FIPS[b]; L = 100000
    v = [model(b,L,1), model(b,L,k), model(b,L,k,True), model(b,L,10), model(b,L,50), model(b,L,1,True)]
    print(f"{b:>5} {2*b:>6} {k:>2} | " + "  ".join(f"{x:>10.2f}" for x in v))

rule("Table 5  extra cost relative to the FIPS minimum")
print(f"{'bits':>5} {'k=10':>8} {'k=50':>8} {'+Lucas':>8}")
for b in SIZES:
    k = FIPS[b]; L = 100000; base = model(b, L, k)
    print(f"{b:>5} {100*(model(b,L,10)/base-1):>+7.1f}% {100*(model(b,L,50)/base-1):>+7.1f}% "
          f"{100*(model(b,L,k,True)/base-1):>+7.1f}%")

rule("Table 6  trial-division limit (cost relative to the best limit)")
print(f"{'bits':>5} {'best':>7} " + " ".join(f"{L:>8}" for L in LIMS))
for b in SIZES:
    y = {L: model(b, L, FIPS[b]) for L in LIMS}; mn = min(y.values())
    best = [L for L in LIMS if y[L] == mn][0]
    print(f"{b:>5} {best:>7} " + " ".join(f"{100*y[L]/mn:>7.0f}%" for L in LIMS))

rule("Table 7  AKS: fitted growth and extrapolation")
ab, at = [], []
for r in csv.DictReader(open('data/aks.csv')):
    ab.append(math.log(int(r['bits']))); at.append(math.log(float(r['aks_seconds'])))
A = np.polyfit(ab, at, 1)
res = np.array(at) - np.polyval(A, ab)
print(f"  fitted exponent on log2(n): {A[0]:.2f}   R^2 = {1-res.var()/np.var(at):.4f}   "
      f"residual sd {res.std():.3f} ln-s")
for b in [512, 1024, 2048]:
    secs = math.exp(A[1]) * b**A[0]; gen = model(b, 100000, FIPS[b])
    print(f"  {b:>4} bits: AKS {secs:.2e} s = {secs/3.15e7:.2e} yr | generation {gen:.1f} ms "
          f"| ratio {secs*1000/gen:.1e}")

rule("Reproducibility: two independent trial-division measurements at limit 1e5")
for b in SIZES:
    a = ops[('trial_division_100000', b, 'mean_per_candidate')]; c = sweep[(b, 100000)][0]
    print(f"  {b:>4} bits: run A {a:.6f} ms   run B {c:.6f} ms   difference {100*abs(a-c)/c:.1f}%")
