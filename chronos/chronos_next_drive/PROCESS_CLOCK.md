# Finite clocks in the Lugano process

**Question.** Can clocks and ordinary finite-delay links realize the *earlier record* in a deterministic process with logically consistent cyclic influence, or merely produce its output after all choices arrive? This tests the three-lab Araújo–Feix/Baumeler–Wolf (Lugano) process, not a modification of the Galileon cone model.

## Model and falsifier

The process function is W(o_A,o_B,o_C)=((1−o_B)o_C,(1−o_C)o_A,(1−o_A)o_B). Each lab chooses a one-bit map f_j and outputs o_j=f_j(i_j). The logical equation i=W(f(i)) is not a discrete or continuous time evolution law. We compare a simultaneous sample-and-hold update, a single-lab clock tick with links of nonnegative pure read delays d_ij, and an ordinary physical event with a sealed record. A site holds its register between ticks, and changing f during a settling test is excluded.

**Unique consistent state.** W takes only {000,e_A,e_B,e_C}; W_j ignores its own output. Let b=f(000). If W(b)=0, zero is fixed. A distinct fixed i=e_j would require W_j(b)=1 because f(e_j) differs only in coordinate j, a contradiction. If W(b)=e_j, then i=e_j is fixed by the same independence and one-hot range; no other state is fixed. This short proof concerns this W, not arbitrary process functions.

**Failure of periodic selection.** Exhaustive audit of all 64 profiles × 8 initial states finds nonfixed synchronous cycles for exactly III and NNN (I identity, N negation). For example III gives 100→010→001→100, with unique fixed point 000. Serial repetitions of a particular order do not resolve it in general: six of 384 (profile, sweep permutation) pairs have nonfixed periodic states despite each site ticking each sweep.

This failure persists for **three distinct clock periods** and an open positive-delay region. Set III and periods (30,40,60) with offsets (1,6,3). The tick times in the first 120 units are (1,3,6,31,46,61,63,86,91), in order A,C,B,A,B,A,C,B,A. Minimum gap, including across the period boundary, is 2. When every directed link has delay strictly between 0 and 2, every earlier write has arrived at the next tick. Starting from constant prehistory 010, successive held states are
\[
010,011,001,101,101,101,100,110,010.
\]
They recur and never reach 000. Four of eight settled histories enter this periodic trajectory. The example survives phase perturbations preserving order and the strict gap. Shrinking tick gaps and delays at a fixed ratio within this region only changes the period; a unique fixed point still does not select a state.

## Random clocks can select a *future* fixed point

**Existence of a successful sweep.** Work first with output states o↦f(W(o)), whose fixed outputs biject to fixed inputs. Replace the maps of already-correct output coordinates by constants at their fixed values. The clamped process still has the same unique fixed output. Unless the state is fixed, some unmatched site is enabled; in a binary domain a change makes it correct. That update agrees with the original rule on that site. Repeat without undoing correct bits. Every corrected output came from a nonconstant one-bit map, so its input register is also corrected. Once outputs are settled, tick all remaining sites once to correct any invisible inputs without changing outputs. This gives a permutation of all sites that selects the fixed input from every starting input. Separately, the code replays all 512 pairs with separated ticks and six unequal positive delays.

**Finite-lag Poisson selection.** Let three independent rates λ_i be positive, Λ=Σλ_i, and each delayed read use a sample of age at most d. In a block reserve an initial quiet guard d, three slots of width w separated by guards d, and a final guard d. Require exactly one ring of the appropriate site in its slot and no other rings. At the end of the initial guard, all histories sampled by the first update agree; use the permutation from the sweep proof for this state. Each later update samples the previous ones, and at the end of the final guard all sampled states are fixed. Conditional on any past, the block probability is bounded below by
\[
p_*=(\lambda_A\lambda_B\lambda_C) w^3 e^{-\Lambda(4d+3w)}.
\]
With w=1/Λ, T_b=4d+3/Λ and p_*=(∏ λ_i/Λ) exp(−3−4Λd). Hence P(T_settle>nT_b)≤(1−p_*)^n, proving almost-sure settling with **fixed** settings under these delayed-read semantics. The bound is conservative, and does not cover latencies or hidden queues without a finite bound.

**Sharp fresh-read exponent.** At d=0 a continuous-time Markov chain describes the registers. A constant local output makes the resulting dependencies acyclic (e.g. o_C=1 gives B→A→C). For mixed I/N profiles, rotate indices or combine reflection with complementing all local output maps. For NII a strict rank on nonstuttering transitions in lexicographic state order is [1,4,0,5,2,3,7,6]. An [independent graph count](../../research-mission/process-clock-verification/clock_oracle.py) checks that all 62 non-exceptional profiles are acyclic without self-stutter edges. Their transient generators are triangular after ordering, with decay exponent at least μ=min λ_i. For III and NNN, 000 is absorbing, 111 feeds the 6-state singleton/double cycle, and the following local transitions occur: singleton i jumps to zero at λ_i or to double (i,j) at λ_j where j is next in the relevant orientation; the double removes i at λ_i. The cycle characteristic factor is
\[
\det(sI-Q_6)=\prod_i(s+\lambda_i+\lambda_j)(s+\lambda_i)-\prod_i\lambda_i^2.
\]
By irreducibility of the transient cycle block its spectral abscissa is a real Perron root. Its decay exponent g is the root with s=−g and 0<g<μ. At g₀=μ(3−√5)/2 set c=1−g₀/μ. The product divided by ∏λ_i² is at least c³∏(c+λ_j/λ_i)≥c³(c+1)³=1, by AM–GM on products of the cyclic ratios. The product decreases up to μ, hence g≥g₀. Equal rates attain g₀; the computed worst mean hitting time there is 10/(3λ), from 111 (from a singleton/double the mean is 2/λ and 3/λ, respectively). This is not a claim that the finite-lag chain has this exponent.

**A causal scaling limit.** When λ_i=k r_i and d=D/k, the block probability stays fixed and positive, while T_b scales as 1/k. For any fixed time t>0 after the settings become available to the apparatus, the instantaneous result converges in probability to the new fixed point as k→∞. For any fixed t<0 every finite k has the same pre-choice record for both choices, so their limit does too. No uniform approximation at the choice event is asserted. This constructive limit separates rapidly computing the logical answer from making it available in the past.

## Same-clock discriminator

Arrange A and the late randomizer at the same station, so the chronological order of their events is one proper-clock reading, not a coordinate comparison. Fix o_A=o_B=0 and initially o_C=0; later set o_C to a fresh fair bit b. In the idealized formula take t=0 at the C setting's onset, with its actual causally delayed arrival at A at t=d. An A register initially at zero yields
\[
P(i_A(t)=1\mid do(b))=b\, [1-e^{-\lambda_A(t-d)_+}] .
\]
The same final settings give i_A=b algebraically. But a sealed A record read before even generating the late bit has P(R=b)=1/2, independent of common precursor randomness if b is fresh. The later read with nonzero bit contrast is a positive control. Include failures and do not let the future bit select which early record is displayed.

A hardware test should establish a timestamp guard beyond hardware latencies, generate b only after the seal, retain every trial and run a later positive control. For a preregistered example with N=10,000 and conditional guessing null ≤.502 (including an independently justified bias bound), an unconditional rate ≥.53 has one-sided Hoeffding bound exp[−2N(.53−.502)²]≈1.55e−7. A marginally balanced seed alone does not establish this conditional null; check leaks, missing data and scoring rules independently. This is a sensitivity calculation, not an experimental observation.

**Future selection control.** Generate a uniform early 3-bit word i, compute W(f_b(i)) later and retain only equality. Each choice succeeds exactly 1/8, with R=b in the selected data and zero unconditional contrast. Thus equal success probabilities are not a protection. For first-record marginals P_b with TV≤ε, acceptance p_b>0 and accepted subdistributions q_b≤P_b, subtracting rejected masses from Σ min(P₀,P₁) yields overlap at least max(0,p₀+p₁−1−ε). The accepted conditional TV is at most
\[
D_\mathrm{acc}\le\min\{1,(1+\epsilon-\min(p_0,p_1))/\max(p_0,p_1)\}.
\]
For ε=0 this is sharp by disjoint accepted parts with minimal necessary overlap; equal acceptance .75 therefore caps apparent contrast at 1/3. The classical equality check p=1/8 is not the d=8 dephased Bell construction's p=1/64 (see [Carney 2026, §3](https://arxiv.org/html/2609.08716)). Both use heralds produced after the sealed event.

**Feedback-composability discriminator.** Suppose a standalone claimed earlier channel has normalized columns K(r|b). Route its earlier record to the chooser by an extra *ordinary forward link* and choose b=f(r). If K is context-independent and composed by multiplying the two local kernels, the closed weights are K(r|f(r)). Minimizing or maximizing the total over deterministic f gives Σ min_b K(r|b)=1−D or Σ max_b K(r|b)=1+D, D=TV(K₀,K₁). Therefore free normalized closure for every such forward policy requires D=0. A perfect earlier copy and f(r)=1−r have zero consistent weight; for K=[[.8,.3],[.2,.7]] the extremes are .5 and 1.5. Any normalized repair of an extremal policy must change its weights by at least D in L¹. This falsifies the *product, context-independent extension* of a nontrivial earlier channel, not spacetime models where adding the ordinary link changes the effective interactions or allowed choices. The link goes beyond the product local interventions of the original three-lab theorem. Measure the independent-choice channel and its modified feedback extension separately.

## Prior art and next decision

| Primary source | What it supports | What it does not test here |
|---|---|---|
| [Baumeler & Wolf (2016)](https://doi.org/10.1088/1367-2630/18/1/013036); [Baumeler et al.](https://doi.org/10.1088/1361-6382/ab4973) | Logical consistency/unique fixed points under local operations; reversible extensions, including continuous-valued relatives. | Attraction from a prepared state with physical clocks. |
| [Baumann et al. (2022), §V.D](https://doi.org/10.1103/PhysRevResearch.4.013180) | Restrictions on proposed separate quantum clocks in time-reversed Lugano. | Classical held-state feedback, finite read lags, and this model's Poisson settling. |
| [Wechs et al. (2023), Eq. (4)](https://arxiv.org/abs/2201.11832); [Steffinlongo and Dourdent (2026)](https://doi.org/10.1103/9jss-yf1c) | Time-delocalized subsystem realization, and quantum switch reproducing a related SHIFT measurement with quantum inputs, respectively. | An unconditioned record sealed before a later independent write. |
| [Salzger and Vilasini (2026 preprint), §6](https://arxiv.org/html/2605.08351#S6) | Under relativistic process-box and fine-grained closed-lab assumptions in an acyclic spacetime, the time-delocalized construction violates Acting Once when used to violate a causal inequality. | No contradiction with the time-delocalized logical construction and no result ruling on a new dynamical spacetime that violates the given hypotheses. |
| [Carney (2026 preprint)](https://arxiv.org/abs/2609.08716) | Categorical trace and postselected Bell construction. | A herald-independent early bit. |

Timing-dependent attractors are known more broadly, e.g. [Perrot, Sené and Tapin (2024)](https://doi.org/10.4230/LIPIcs.SAND.2024.19). The targeted search did not identify this exact finite-lag and stamped-record audit; no priority claim. [Executable](process_clock.py), [numeric audit](../../research-mission/process-clock-verification/results.json), and [archived primary papers](../../PAPER/process-clock/MANIFEST.json) are local.

**Decision:** Keep these as positive ordinary computation and negative early-record controls. Retarded clock acceleration and future conditioning can both reproduce the algebraic output, but neither yields physical earlier receipt. A surviving candidate must state what physical influence reaches the sealed earlier record and provide a normalized dynamical prediction for both the independent choice and the extra forward-wire test, or explain a measurable failure of composability without silently restricting the knob. No hardware run or physical backward channel was demonstrated.
