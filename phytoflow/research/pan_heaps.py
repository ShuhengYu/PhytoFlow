"""Power laws on complete, detected groups. All fits use untransformed counts."""
from math import comb
import numpy as np
from scipy.optimize import minimize_scalar
from .tables import check


def power_fit(y, increment=False):
    """Profile the positive scale out of least squares. Fit from n=2 for increments."""
    y=np.asarray(y,dtype=np.float64)
    if increment:
        y=y[1:]
    x=np.arange(2 if increment else 1,len(y)+(2 if increment else 1),dtype=float)
    if not np.any(y>0) or (increment and not np.any(y[1:]>0)):
        return None
    logs=np.log(x)*(-1 if increment else 1)
    def model(power):
        v=np.exp(logs*power)
        scale=float(v@y/(v@v))
        fit=scale*v
        err=y-fit
        return float(err@err),scale,fit
    # n and the number of groups are bounded. Extremely steep, boundary-only
    # declines cannot identify a finite exponent from these data.
    upper=100. if increment else 1.
    opt=minimize_scalar(lambda z:model(z)[0],bounds=(0.,upper),method="bounded",options={"xatol":1e-11})
    if not opt.success:
        return None
    # Test the exact decision boundary too. A numerical optimizer may stop
    # just above one for an exact reciprocal sequence.
    exponent=min((0.,1.,opt.x,upper),key=lambda z:model(z)[0])
    if increment and exponent>=upper-1e-5:
        return None
    sse,scale,predicted=model(exponent)
    sst=float(np.sum((y-y.mean())**2))
    return dict(scale=scale,exponent=float(exponent),sse=sse,r2=1.-sse/sst if sst else None,
                fitted=([None] if increment else [])+predicted.tolist())


def first_detection(binary):
    """P(first detection at m | k positives among n independent of the order)."""
    n=binary.shape[1]
    frequency=np.bincount(binary.sum(axis=1),minlength=n+1)[1:]
    kernel=np.array([[comb(n-m,k-1)/comb(n,k) for m in range(1,n+1)]
                     for k in range(1,n+1)],dtype=float)
    return frequency,kernel


def random_orders(binary, rng, repeats):
    packed=[int.from_bytes(b,"little") for b in np.packbits(binary.T,axis=1)]
    rows=np.empty((repeats,len(packed)),dtype=float)
    for i in range(repeats):
        seen=0
        for j,idx in enumerate(rng.permutation(len(packed))):
            current=packed[idx]
            rows[i,j]=(current & ~seen).bit_count()
            seen|=current
    return rows


def heaps(binary, options, report):
    n=binary.shape[1]
    check(n>=4,"Heaps requires ≥4 ingroup materials / 幂律拟合至少需要 4 份内群材料")
    seeds=[np.random.default_rng(s) for s in np.random.SeedSequence(options.seed).spawn(3)]
    freq,kernel=first_detection(binary)
    exact=freq@kernel
    orders=random_orders(binary,seeds[0],options.permutations)
    draws=options.bootstrap
    # Exact expectation is a linear functional of the occupancy histogram.
    # Multinomial resampling is equivalent to sampling all eligible groups with replacement.
    exact_rep=seeds[1].multinomial(int(freq.sum()),freq/freq.sum(),size=draws)@kernel
    order_rep=seeds[2].multinomial(len(orders),np.full(len(orders),1/len(orders)),size=draws)@orders/len(orders)
    curve=[dict(n=i+1) for i in range(n)]
    fits=[]
    for method,mean,reps,unit in (("exact",exact,exact_rep,"group"),("permutation",orders.mean(0),order_rep,"order")):
        for increment,target in ((False,"pan"),(True,"new")):
            values=mean if increment else mean.cumsum()
            replicates=reps if increment else reps.cumsum(axis=1)
            params=power_fit(values,increment)
            rec=dict(method=method,target=target,first_n=2 if increment else 1,last_n=n,
                     kappa=None,gamma=None,kappa_d=None,alpha=None,r2=None,sse=None,
                     scale_lo=None,scale_hi=None,exponent_lo=None,exponent_hi=None,
                     direction="undetermined",interval_status="not_estimable",
                     bootstrap_unit=unit,requested=draws,valid=0,permutations=options.permutations if method=="permutation" else None,
                     seed=options.seed)
            if params:
                exp=params["exponent"]
                rec["kappa_d" if increment else "kappa"]=params["scale"]
                rec["alpha" if increment else "gamma"]=exp
                rec.update(sse=params["sse"],r2=params["r2"],
                           direction="open" if (exp<=1 if increment else exp>0) else "closed")
                valid=[(r["scale"],r["exponent"]) for y in replicates if (r:=power_fit(y,increment))]
                rec["valid"]=len(valid)
                if len(valid)>=max(20,0.8*draws):
                    (a,b),(c,d)=np.quantile(valid,[.025,.975],axis=0).tolist()
                    boundary=(b<=1<d if increment else b<=0<d)
                    rec.update(scale_lo=a,scale_hi=c,exponent_lo=b,exponent_hi=d,
                               interval_status="crosses_boundary" if boundary else "conditional")
                else:
                    rec["interval_status"]="too_few_valid"
            fits.append(rec)
            key=method+"_"+target
            for i,r in enumerate(curve):
                r[key]=float(values[i])
                r[key+"_fit"]=params["fitted"][i] if params else None
    for data,file in ((fits,"heaps_fit.tsv"),(curve,"heaps_curve.tsv")):
        report.write(file,list(data[0]),(["NA" if v is None else v for v in row.values()] for row in data))
    return dict(fits=fits,curve=curve,disagree=any(a["direction"]!=b["direction"] for a,b in zip(fits[::2],fits[1::2])),
                method="Original-scale least squares. N=kappa*n^gamma (1..N, 0≤gamma≤1), new=kappa_d*n^(-alpha) "
                "(2..N, alpha≥0). Exact first-detection probability C(N-n,k-1)/C(N,k) for k positives. "
                "Permutation fits use mean curves over seeded orders without replacement. Percentile 95% intervals resample "
                "groups for exact expectations and orders for permutation means (Monte Carlo error only). Neither samples new materials. "
                "Gamma>0 and alpha≤1 indicate open directions. Finite cumulative growth alone cannot establish openness. "
                "Zero or single-step increments do not identify a finite decay. Constant responses have no R².")
