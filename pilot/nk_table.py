import numpy as np
def v(r,k,m): return 2*(1-r)**2*(1+(k-1)*r)**2/(k*(k-1)*(m-1))
Z = 1.6449 + 0.8416
def nmin(d, rc, k):
    rf = rc + d
    for m in range(3, 2001):
        if d/np.sqrt(v(rf,k,m)+v(rc,k,m)) >= Z: return m
    return None
def icc1(X):
    n,k = X.shape; gm = X.mean(); rm = X.mean(1)
    msr = k*((rm-gm)**2).sum()/(n-1); msw = ((X-rm[:,None])**2).sum()/(n*(k-1))
    return (msr-msw)/(msr+(k-1)*msw)
def simpower(d, rc, k, m, reps=4000, seed=1):
    g = np.random.default_rng(seed); rf = rc+d; hit = 0
    se = np.sqrt(v(rf,k,m)+v(rc,k,m))
    for _ in range(reps):
        F = np.sqrt(rf)*g.standard_normal((m,1)) + np.sqrt(1-rf)*g.standard_normal((m,k))
        C = np.sqrt(rc)*g.standard_normal((m,1)) + np.sqrt(1-rc)*g.standard_normal((m,k))
        hit += (icc1(F)-icc1(C))/se >= 1.6449
    return hit/reps
# pooled equal-n estimates from confirm_primary.txt, wD shares
wD = np.array([13.57,7.17,9.57,27.33]); s = wD/wD.sum()
F = np.array([0.095,-0.152,-0.147,-0.047]); C = np.array([0.376,-0.328,-0.152,0.213])
print("pooled equal-n ICC flight %.3f  GC %.3f" % (s@F, s@C))
rcs = [("truncated at 0 (flight est. <0, GC est. treated as 0)", 0.0), ("as estimated: control ICC = pooled GC", round(float(s@C),3)), ("upper sensitivity: control ICC 0.25", 0.25)]
for lab, rc in rcs:
    print(f"\n== baseline control ICC = {rc}  [{lab}]; flight ICC = control + dICC")
    print("dICC | " + " | ".join(f"k={k}" for k in (3,4,5,7,10)))
    for d in (0.15,0.20,0.25):
        print(f"{d:.2f} | " + " | ".join(str(nmin(d,rc,k)) for k in (3,4,5,7,10)))
print("\n== simulation check (4000 reps, Gaussian block model, one-sided 5%, normal approx with v at true ICCs)")
for d,rc,k in [(0.20,0.0,7),(0.20,0.125,7),(0.25,0.0,4),(0.15,0.125,10)]:
    m = nmin(d,rc,k); print(f"dICC {d} rc {rc} k {k}: n={m} per group -> simulated power {simpower(d,rc,k,m):.3f}")
