"""Finite-clock selection and timestamped controls for the AF/BW process."""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import Counter
from itertools import permutations, product
import json
import math
from pathlib import Path

import numpy as np

STATES = tuple(product((0,1),repeat=3))
LOCAL = dict(zip(("0","I","N","1"),product((0,1),repeat=2)))
PROFILES = tuple(product(LOCAL,repeat=3))
ORDERS = tuple(permutations(range(3)))
I0 = STATES[0]


def lugano(outputs):
    a,b,c = outputs
    return ((1-b)*c,(1-c)*a,(1-a)*b)


def simultaneous(profile,state):
    return lugano(tuple(LOCAL[f][x] for f,x in zip(profile,state)))


def tick(profile,state,lab):
    new = simultaneous(profile,state)[lab]
    return state[:lab]+(new,)+state[lab+1:]


def sweep(profile,state,order):
    for lab in order:
        state = tick(profile,state,lab)
    return state


def fixed(profile):
    x, = (x for x in STATES if simultaneous(profile,x)==x)
    return x


def cycle(advance,start):
    xs = []
    while start not in xs:
        xs.append(start)
        start = advance(start)
    return tuple(xs[xs.index(start):])


def delayed(profile,state,ticks,delay):
    """Each receiver samples the other labs' outputs at the link-retarded time."""
    times = [[-math.inf] for _ in state]
    bits = [[x] for x in state]
    last = -math.inf
    samples = []
    for t,lab in ticks:
        if not t>last:
            raise ValueError("require strictly ordered ticks")
        last = t
        o = tuple(LOCAL[f][bits[k][bisect_right(times[k],t-delay[lab][k])-1]]
                  for k,f in enumerate(profile))
        new = lugano(o)[lab]
        times[lab].append(t)
        bits[lab].append(new)
        samples.append((t,lab,tuple(v[-1] for v in bits)))
    return samples


def unequal_schedule():
    return sorted((t,k) for k,(period,offset) in enumerate(((30,1),(40,6),(60,3)))
                  for t in range(offset,240,period))


def generator(profile,rates):
    q = np.zeros((8,8))
    for j,x in enumerate(STATES):
        for lab,rate in enumerate(rates):
            k = STATES.index(tick(profile,x,lab))
            if j!=k:
                q[j,k] += rate
                q[j,j] -= rate
    return q


def spectrum(profile,rates):
    ix = STATES.index(fixed(profile))
    transient = np.delete(np.delete(generator(profile,rates),ix,axis=0),ix,axis=1)
    return -np.max(np.linalg.eigvals(transient).real),np.linalg.solve(-transient,np.ones(7))


def delayed_block(rates,lag):
    """Return block duration and guaranteed success under independent Poisson ticks."""
    if len(rates)!=3 or not all(math.isfinite(x) and x>0 for x in rates):
        raise ValueError("requires three positive finite rates")
    if not math.isfinite(lag) or lag<0:
        raise ValueError("requires finite nonnegative lag")
    total = sum(rates)
    return 4*lag+3/total,math.prod(r/total for r in rates)*math.exp(-3-4*total*lag)


def read_probability(clock,choice,rate,lag):
    """A=B output 0, C output changes from 0 to choice at clock zero."""
    return -choice*math.expm1(-rate*max(0.,clock-lag))


def selection_bound(p0,p1,leakage=0.):
    """Sharp TV bound from acceptance probabilities and pre-choice marginal TV."""
    if not 0<p0<=1 or not 0<p1<=1 or not 0<=leakage<=1:
        raise ValueError("invalid acceptance or TV")
    return min(1.,(1+leakage-min(p0,p1))/max(p0,p1))


def composition_masses(channel):
    """Min/max naive closed-loop mass under a deterministic forward policy."""
    return np.min(channel,axis=1).sum(),np.max(channel,axis=1).sum()


def audit():
    synchronous_bad = []
    sweep_bad = []
    permutation_counts = Counter()
    worst_mean = 0.
    gaps = []
    for p in PROFILES:
        goal = fixed(p)
        if any(len(cycle(lambda s:simultaneous(p,s),x))>1 for x in STATES):
            synchronous_bad.append(p)
        for order in ORDERS:
            bad = [x for x in STATES if len(cycle(lambda s:sweep(p,s,order),x))>1]
            if bad:
                sweep_bad.append(dict(profile=p,order=order,initial=bad))
        for x in STATES:
            permutation_counts[sum(sweep(p,x,o)==goal for o in ORDERS)] += 1
        gap,mean = spectrum(p,(1.,1.,1.))
        gaps.append(float(gap))
        worst_mean = max(worst_mean,float(np.max(mean)))
    return dict(profiles=len(PROFILES),synchronous_fail=synchronous_bad,sweep_fail=sweep_bad,
                successful_permutations_per_pair=dict(sorted(permutation_counts.items())),
                min_gap=min(gaps),worst_mean=worst_mean)


def run():
    result = audit()
    print("64 profiles; synchronous failures:",result["synchronous_fail"])
    print("periodic sweep failures:",len(result["sweep_fail"]),"/",64*6)
    print("512 start/profile pairs: successful permutation counts",result["successful_permutations_per_pair"])
    print(f'equal-rate min decay exponent={result["min_gap"]:.12g}; worst mean={result["worst_mean"]:.12g}')
    delays = ((0.,.6,1.5),(1.3,0.,.4),(.8,1.7,0.))
    track = delayed(("I",)*3,(0,1,0),unequal_schedule(),delays)
    assert track[8][2]==track[-1][2]==(0,1,0) and all(x!=I0 for _,_,x in track)
    print("positive-delay orbit (first period):"," -> ".join("".join(map(str,x)) for _,_,x in track[:9]))
    result["delayed_periodic"] = dict(periods=(30,40,60),phases=(1,6,3),delays=delays,track=track)
    result["poisson_block_example"] = dict(rates=(1.,1.,1.),lag=.25,block=delayed_block((1.,1.,1.),.25))
    time = (-1.,0.,.25,.5,1.,2.,5.)
    result["forward_record"] = [(t,read_probability(t,0,1.,.25),read_probability(t,1,1.,.25)) for t in time]
    print("read response (clock, P(R=1|0), P(R=1|1)):",result["forward_record"])
    selected = np.array([[sum(x[0]==y and simultaneous(("0","0",str(b)),x)==x
                              for x in STATES)/len(STATES) for y in (0,1)] for b in (0,1)])
    rate = selected.sum(axis=1)
    accepted = selected/rate[:,None]
    result["future_selection"] = dict(acceptance=rate.tolist(),unconditional_tv=0.,
                                       accepted_tv=float(.5*np.abs(accepted[0]-accepted[1]).sum()),
                                       equal_rate_cap_at_p_075=selection_bound(.75,.75))
    result["naive_feedback"] = dict(perfect=composition_masses(np.eye(2)),
                                     noisy=composition_masses(np.array([[.8,.3],[.2,.7]])))
    result["scope"] = "ordinary retarded Boolean network; selected fixed point and a shuttered earlier record are distinct"
    print("future equality selection:",result["future_selection"])
    print("naive feedback normalization:",result["naive_feedback"])
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
