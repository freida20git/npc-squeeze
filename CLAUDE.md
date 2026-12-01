# CLAUDE.md — NPC transport under mechanical squeezing (Raveh lab, HUJI)

Read this fully before writing code. If something is unclear or seems missing, ask; do not invent.

## 1. Project context

**Terms.** NPC = nuclear pore complex, the channel through the nuclear envelope. FG = phenylalanine-glycine repeat
proteins that fill the channel and form a selective barrier. Passive transport = cargo crossing on its own; its
permeability drops steeply with size. Facilitated transport = cargo carried by a receptor (importin, NTR) that binds
the FG repeats; much less size-sensitive. MW = molecular weight. N/C = nuclear-to-cytoplasmic concentration ratio.
PI = principal investigator (Barak Raveh). Squeezing = the cell being compressed, which flattens it.
You do not have the papers and do not need them: every number you need is in this file or in `data/`.

**Goal.** Explain why mechanical squeezing of a cell affects passive and facilitated
nucleocytoplasmic transport differently. Force on the nucleus (through the LINC complex)
raises NPC permeability, and the two routes respond differently with cargo size (Andreu 2022).
The hypothesis under test: the pore itself widens, lowering the FG barrier. We also ask how
cell shape matters (a squeezed cell is flat: thin gap between nucleus and cell membrane at
top/bottom, thicker at the sides) and whether regional differences come from cargo delivery
(access to pores) or from the pore itself.

**Approach.** A deliberately minimal model (PI's direction, Occam's razor): the cell is an
ellipse as an abstraction of squeezing, not a fitted shape. Ingredients are added only when
the model fails to explain something. Comparison to lab shape and transport data comes later.

**Two layers.**
- Layer A = pore level (what crossing a pore costs, as a function of cargo size, transport type,
  pore radius). Comes from Raveh et al. 2025 (yeast Brownian-dynamics NPC model).
- Layer B = cell level (geometry, diffusion toward pores, dilation, N/C). This is what we build.
- The interface between them is one quantity: permeability P(MW, R) for passive and facilitated cargo.

**Papers (what each is for).**
- Raveh et al. 2025, PNAS: pore-level permeability vs cargo size and pore radius (Fig. 6C/D,
  simplified cylinder, 32 FG Nups, radii 13–25 nm in 1.5 nm steps). Defines permeability P:
  flux through one NPC = P × (concentration difference), in molecules/s/µM/NPC. Yeast, and
  their absolute P are scaled by one constant to match experiment (Fig. 2A), so only RELATIVE
  P are trusted.
- Sau et al. 2025, Nature (MINFLUX, human cells): pore-level numbers (dwell ≈ 10 ms is quoted
  there from earlier work, in-pore D ≈ 0.055 µm²/s). Used for placeholders and later checks.
- Andreu et al. 2022, Nat. Cell Biol.: transport under stiffness (1.5 vs 30 kPa gels). Cargo
  sizes 27–67 kDa; mean cell volumes. Its passive data are used later to fit α; its facilitated
  data are held out for validation.

**Pipeline.** 1 Data → 2 Representation → 3 Fit → 4 Validation and insights. We are at steps 1–2
plus a first implementation (v0). Rules for the whole project:
- Every assumption must be justified (cite source) or tested (show output).
- Flag anything you add that is not in this file, in your reply and in a code comment.
- Fit data and validation data stay separate: never tune on validation data.
- Write pass criteria BEFORE running a test.

## 2. What to build

**v0 (build first): cell simulation with the pore as a lookup of Raveh's measured permeability.**
**v1 (after v0 runs): swap the lookup for an analytic rule fit to Raveh's data**, and run the same
experiments. Both share the same cell simulation; only the pore component changes.

Guardrails:
- Plain functions and small dataclasses. No frameworks, plugin systems or class hierarchies.
- numpy vectorization; no GPU or compiled code. Must run in Colab/locally in minutes.
- Implement ONLY what is in sections 3–5 (including 4b). No Ran cycle, no NLS binding step, no 3D, no force
  model, no emergent congestion.
- Every equation gets a docstring: equation, units, source. Every numeric value lives in
  `params.yaml` with its source and status (sourced / placeholder / swept). No magic numbers.
- Use explicit random seeds; report results over several seeds.

Repo layout:
```
npc-squeeze/
  CLAUDE.md  README.md  params.yaml
  data/                    # each file with a provenance note
  npcsim/  geometry.py  pore.py  dwell.py  simulate.py
  notebooks/  01_pore_rule.ipynb  02_sanity_checks.ipynb  03_experiments.ipynb
  tests/
```
`simulate.py` asks the pore model for a permeability and never cares how it was obtained
(lookup now, rule later). Notebooks import from `npcsim/` and never redefine equations.
Stack: Python 3.10+, numpy, scipy, matplotlib, pyyaml, pytest.

## 3. The model in words

A 2D side view of a cell. An elliptical cell (aspect ratio e, constant area) contains a circular
nucleus at its center. N_pore pores sit evenly spaced on the nuclear boundary. Cargo particles
diffuse in the cytoplasm and in the nucleus, reflect off the cell membrane and the nuclear
envelope, and can cross the envelope only through pores. Squeezing (e > 1) flattens the cell,
so the gap g(θ) between nucleus and membrane becomes thin at top/bottom and thicker at the sides.
Force is a hypothesis: squeezing also widens pores, R(θ) = R₀[1 + α(e − 1)w(θ)]. The output is
how the nuclear-to-cytoplasmic ratio N/C evolves for passive and facilitated cargo.

**Cargo types.**
- Passive-only cargo: crosses in both directions with the passive permeability P_pass(MW, R).
- Facilitated cargo: in the cytoplasm it is bound to an importin (importins are assumed always
  available) and crosses toward the nucleus with P_fac(MW, R). On arrival in the nucleus it is
  released irreversibly (the minimal stand-in for Ran) and behaves as passive: it can only go
  back through a pore with P_pass. In the cytoplasm it is bound again. Well-mixed steady state:
  N/C = P_fac / P_pass.
- Simplifications (state them in code comments): both cargo types use the diffusion constant of the cargo's own MW,
  although facilitated cargo really diffuses bound to importins (larger, slower); this changes access timing only,
  not the well-mixed steady state. The facilitated lookup also uses the cargo's MW for now, although Raveh's
  facilitated curves are indexed by the whole NTR:cargo complex MW (see Open: facilitated MW).

**Crossing.** A particle within a zone around a pore (on its own side) crosses at rate
k = s·P / (602·V_zone). A crossing particle is held in the pore for a dwell time ~ Exponential(τ),
then released on the far side at that pore. Aborted attempts are already inside Raveh's P (it counts
completed crossings), so no separate "return" step.

**Three experiments (the point of the model).** To separate causes, the cell shape and the
dilation law use SEPARATE squeezing knobs: e_geo (shapes the cell) and e_pore (enters the
dilation law).
1. geometry only: e_geo varied, e_pore = 1 (pores stay at R₀);
2. dilation only: e_geo = 1 (round cell), e_pore varied;
3. both: e_geo = e_pore (the realistic case).
Run each for passive and facilitated cargo, over a sweep of the scale factor s (see below).
Reading: if a route follows run 2, the pore explains it; if run 1, delivery through the gap
does; if it needs run 3, they interact. The flux around the nucleus vs θ shows whether regional
differences come from delivery or from the pore. Small s = crossing-limited (pore is the
bottleneck); large s = access-limited (the gap matters).

## 3b. FG cloud and access (OPEN, not implemented; v0 unchanged until agreed)

**Access (null model).** Delivery of cargo to a pore through the gap, identical for both routes. It is the
geometric baseline: a thinning gap alone is expected to change both routes by a similar factor. Access is not a
separate knob; it is what the simulation does with the geometry. The cloud is measured against it.

**FG cloud (PI's hypothesis).** FG repeats extend out of the NPC into the cytoplasmic gap near the envelope.
- Reach λ = 0.1 µm is a PLACEHOLDER (our choice, about half of the ~200 nm importin localization distance in
  Sau et al. 2025, Nature 640, p. 827, Discussion; that distance is from the pore centre, not an FG extent). Sweep λ.
- Fill fraction: φ(θ) = min(1, λ / g(θ)). At g = 1 µm, φ = 10%; g = 0.2 µm, φ = 50%; g ≤ 0.1 µm, φ = 100%.
  The cloud's concentration therefore rises as the gap thins because the FG mass is confined to less space
  (assumed: concentration, not sideways spreading).
- Route-selective effect, applied as a rate multiplier on crossings at each pore. Passive cargo gets the passive
  factor in BOTH directions (leaving the nucleus also enters the cloud); facilitated cargo entering from the cytoplasm
  gets the facilitated factor; released cargo leaving the nucleus is passive and gets the passive factor:
  - passive:      B_c = φ · β_c · r                 (β_c ≥ 0: exclusion, sign from Raveh: FG excludes passive cargo)
  - facilitated:  B_c = φ · (β_c · r − n · ε_c)     (ε_c ≥ 0: binding to cloud FG, sign from Raveh: NTRs are helped)
  - effective crossing rate: k_eff = k · exp(−B_c)
  - form (linear in r, as in the pore rule) is an assumption; excluded volume could be steeper.
- **Open choice: form of the passive penalty.** Three options, which differ in whether they change the steady N/C:
  (a) Kinetic slowdown: D inside the cloud is multiplied by f < 1. Changes transit time only; steady N/C unchanged.
  (b) Entry rejection: a passive particle entering the cloud is rejected with probability p_block. Changes the entry
      rate; whether steady N/C changes depends on whether exit from the cloud is also modified.
  (c) Equilibrium exclusion: the cloud lowers the partition coefficient for passive cargo (form above). Changes the
      steady N/C by construction.
  Current v0 choice: (c), because it matches Raveh's free-energy language and the v1 rule, and it is the only option
  that changes the steady N/C Andreu measures. This is a convenience choice, not a result. Size dependence: linear in r
  (as in the pore rule) or steeper (excluded volume); also open.
- Consequence: the cloud changes the concentration just outside the pore, not the two-compartment steady state for
  passive cargo (N/C stays 1). Facilitated N/C rises because the cloud enriches it on the cytoplasmic side.
- Strengths β_c, ε_c are SWEPT. Zero is the cloud-off reference (the access-only null model). The zero point is a
  reference, not a required first run.
- Pore radius is unchanged by the cloud.

**Discriminating test (open).** With the cloud at 0, the facilitated/passive ratio should not change with
gap thinning (access is route-blind). With the cloud on, it should change. Dilation predicts a different sign for
passive cargo (dilation raises it; the cloud lowers it). Separation holds inside the model only, and depends on the
cloud term being correct.

**Open (PI).** Facilitated MW: Raveh's facilitated curves use the MW of the whole NTR:cargo complex (Raveh p. 6), so Andreu's 27–67 kDa cargo bound to importins (~180–220 kDa) lies outside the digitized 10–78 kDa range (the importin masses, ~58 + ~97 kDa, are standard values, not from Andreu); which MW the facilitated lookup should use is unresolved. Penalty form (a)/(b)/(c) and its size dependence; cloud spreading (concentrate vs spread sideways); cloud reach λ; passive penalty form and size
dependence; whether NTR binding in the cloud has the same strength as at the pore; whether the cloud is uniform
around the pore.

## 4. Functions

Geometry (v0 and v1)
```
a = R_cell·sqrt(e),   b = R_cell/sqrt(e)                       # constant area; e = a/b, e = 1 circle
1 <= e <= (R_cell / (R_nuc + g_min))^2                         # raise an error outside this range (g_min = 0.5 µm now; 0.1 µm OPEN, gives e_max ≈ 2.66)
g(θ) = a·b / sqrt((b·cosθ)^2 + (a·sinθ)^2) − R_nuc             # gap, derived; nucleus at center
θ_i = 2π·i / N_pore,  i = 0..N_pore−1                          # pores on the nuclear circle
```
Cargo
```
r[Å] = 6.6 · MW[kDa]^(1/3)                # Raveh SI p.15 (uniform density 1.38 g/cm³); 27 kDa ≈ 20 Å
D = k_B·T / (6π·η·r)                      # Stokes–Einstein
x(t+Δt) = x(t) + sqrt(2·D·Δt)·ξ,  ξ ~ N(0, I₂)     # free 2D step (Raveh's update without force term)
```
Reflection at the membrane and the envelope is our idealization of an impermeable boundary.

Dilation (hypothesis; α and w swept)
```
R_i = R₀ · [1 + α·(e_pore − 1)·w_i]
w_i = 1                                   # uniform
w_i = (1/g_i) / mean_j(1/g_j)             # thin-gap weighting (our definition; same mean dilation)
# w is computed from a gap array passed in, NOT from the cell actually simulated: in the dilation-only run the cell
# is round, so pass the gaps of a cell squeezed to e_pore. Otherwise w = 1 everywhere and the spatial pattern vanishes.
```
Crossing, v0 (lookup)
```
ln P(MW, R) = a(R) + b(R)·ln MW          # MW in kDa, P in molecules/s/µM; Raveh Fig. 6C/D: straight line on log–log, per radius,
                                         # separately for passive and facilitated; b = slope, a = intercept
                                         # (a, b linearly interpolated in R inside 13–25 nm; NO extrapolation)
k = s · P(MW, R_i) / (602 · V_zone)      # per-molecule crossing rate, V_zone in µm³; 602 = 6.022e23 /mol × 1e-6 mol/L ÷ 1e15 µm³/L (1 µM = 602 molecules/µm³; unit conversion, not from a paper)
q = 1 − exp(−k·Δt)  ≈ k·Δt              # probability of crossing in one step (constant-rate assumption)
```
The step k = s·P/(602·V_zone) is our derivation from Raveh's definition flux = P·ΔC; it is not in the paper.
Zone convention (ours, swept): half-disk of radius ℓ_zone = 0.1 µm on the particle's side of the pore;
V_zone = (π·ℓ_zone²/2)·h with depth h = 0.2 µm (Raveh's simulation box is (0.2 µm)³).

Crossing, v1 (analytic rule; replaces the lookup after NB01 verification)
```
ρ/ρ₀ = (R₀/R)^m                           # FG density; m = 2 default (uniform fill), m = 1 alternative (wall layer)
B_pass = (ρ/ρ₀) · β_p · r                 # r in Å, β in per Å
B_fac  = (ρ/ρ₀) · (β_f · r − n·ε)         # n receptor binding sites (n = 4), ε boost per site
P_rule = P₀ · exp(−B)                     # used in place of P in the same k formula
```
Consequence to keep visible in outputs: dilation scales the whole net barrier by ρ/ρ₀; if n·ε > β_f·r
the net barrier is a well and widening the pore would slow facilitated transport. This is a
consequence of our rule, not a sourced result (Raveh's cylinder shows the opposite trend).

Dwell
```
f(t) = (1/τ)·exp(−t/τ),  τ ≈ 10 ms        # placeholder: simplest memoryless choice, swept
```
Outputs
```
N/C(t) = (N_nuc/A_nuc) / (N_cyt/A_cyt),  A_nuc = π·R_nuc²,  A_cyt = π·a·b − A_nuc    # exclude particles inside pores
J_i = crossings at pore i / elapsed time                                              # flux vs θ_i
pore occupancy over time
```

## 4b. Simulation conventions (our choices; implement as stated, flag in code comments)

- Initial condition: all particles uniformly random in the cytoplasm; about 2000 particles per cargo type
  to start (raise if N/C is too noisy). Passive-only runs start the same way (N/C rises from 0 to 1).
- Zone membership: a particle is "in the zone" of a pore if it is within ℓ_zone of the pore point AND on that pore's
  side (radially outside the nucleus for cytoplasmic particles, inside for nuclear ones). If it is in several zones,
  use the nearest pore.
- Each step, a particle in a zone crosses with probability q (section 4), using the R_i of that pore and the species
  rule (facilitated cargo: P_fac in the cytoplasm, P_pass in the nucleus; passive cargo: P_pass both ways).
- On a crossing: remove the particle from free motion for a dwell time ~ Exponential(τ), then place it on the far
  side of the same pore, 0.02 µm from the envelope along the radial direction (our convention), and count it in J_i.
- Boundaries: specular reflection or reject-the-step for the ellipse and the nuclear circle; pick one, document it,
  and show the halving-Δt test passes. Particles may not enter the nucleus except through a crossing event.
- Time step (cost warning): a fixed step small enough to resolve the zone (step length ≲ 0.01 µm, Δt ~ 2e-7 s for
  27 kDa, D ≈ 120 µm²/s) would need ~5e6 steps per simulated second per particle (about 1e11 particle-steps for 10 s
  with 2000 particles); with the digitized data the model needs of order 1–10 s of simulated time to reach steady N/C
  (my rough estimate: crossing rates k ~ 118/s passive and ~1880/s facilitated at R₀ = 13 nm with s = 1, and the cell is
  crossed by diffusion in ~0.6 s). So: use fixed Δt only for small unit-test cases; for production runs use a
  per-particle adaptive step (our choice):
  Δt_i = min(Δt_max, d_i² / (36·D)), d_i = distance to the nearest wall or zone boundary (so a step of rms length
  d_i/3 cannot skip it), Δt_max ≈ 1e-3 s (lower if the gap needs it); inside a zone use a small fixed Δt_zone
  (step ≪ ℓ_zone). Use the actual Δt_i in q = 1 − exp(−k·Δt_i). Validate against the fixed-Δt result on a small cell
  (halving test) and report wall-clock time per simulated second.
- Run length: until N/C changes by less than 2% over 10% of the run, or t_max. Report mean ± s.d. over at least
  5 seeds. Save results and a snapshot of params to `results/`.
- Dilation range: choose the α sweep so that every R_i stays inside the data range (13–25 nm) for all e and w
  (with R₀ = 13 nm, e_max ≈ 2.30 this gives α ≤ (25/13 − 1)/((e_max − 1)·w_max) ≈ 0.71/w_max; compute the bound from R₀, e_max and w_max, don't hard-code it). Raise an error otherwise.
- Unit test for the rate: with P = 602·V_zone (P in molecules/s/µM, V_zone in µm³) and s = 1, k must equal 1 per second.

## 4c. Units (one internal system: µm, s, molecules)

Rules: put the unit in every variable name (`R_nuc_um`, `R0_nm`, `tau_s`, `D_um2_s`, `P_mol_s_uM`) and convert only at the
edges. **R, R₀, R_i always mean PORE radius in nm** (they only enter the dilation law and the P lookup, never the cell
geometry); the cell and nucleus radii are R_cell and R_nuc in µm. Never mix nm and µm in one expression.

| Quantity | Symbol | Unit | Typical value |
|---|---|---|---|
| cell radius, nucleus radius, gap, positions | R_cell, R_nuc, g, x | µm | 8.8, 5.3, 0.5–3 |
| pore radius | R, R₀, R_i | nm | 13–25 (R₀ = 13 default) |
| cargo radius | r | Å (barrier formulas); convert to m for D | 19.8 Å for 27 kDa |
| molecular weight | MW | kDa | 27–67 |
| diffusion coefficient | D | µm²/s | ≈ 120 for 27 kDa |
| viscosity | η | mPa·s (SI: 1 mPa·s = 1e-3 Pa·s) | 0.92 |
| temperature | T | K | 297.15 |
| permeability (Raveh) | P | molecules/s/µM per pore | 1e2–1e4 |
| zone | ℓ_zone, h, V_zone | µm, µm, µm³ | 0.1, 0.2, 0.00314 |
| crossing rate | k | 1/s | at R₀ = 13 nm, s = 1: ~118 (passive), ~1880 (facilitated) |
| time step | Δt | s | 1e-7 to 1e-3 |
| dwell time | τ | s | 0.010 |
| volume | V | fL = µm³ | 627, 2194 |
| flux | J_i | crossings per second per pore | |
| N/C | N/C | dimensionless (2D: number per area ratio) | |
| s, α, e, w, ρ/ρ₀, m, n, ε, B, q | | dimensionless | |
| β_p, β_f | | per Å | 0.16–0.37 |

Conversions: 1 fL = 1 µm³; 1 µM = 602.2 molecules/µm³; 1 nm = 10 Å = 1e-3 µm. Sphere-equivalent radius from a volume:
R = (3V/4π)^(1/3). Diffusion: compute in SI, D = k_B·T / (6π·η·r) with k_B = 1.380649e-23 J/K, T in K, η in Pa·s, r in
m, giving m²/s; then multiply by 1e12 to get µm²/s.

Unit tests (write these first):
- r(27 kDa) = 19.8 Å;
- D(27 kDa) = 120 ± 3 µm²/s at T = 297.15 K, η = 0.92 mPa·s;
- 627 fL → R = 5.31 µm and 2821 fL → R = 8.77 µm;
- the rate test in section 4b (P = 602·V_zone, s = 1 gives k = 1 per second);
- dimension check on the step: sqrt(2·D·Δt) comes out in µm for D in µm²/s and Δt in s.

## 5. Data and parameters (mirror in params.yaml)

| Symbol | Meaning | Value / source | Status |
|---|---|---|---|
| R_nuc | nucleus radius | 5.3 µm = sphere of 627 fL (Andreu Suppl. Note, mean MEF volume) | placeholder (sourced) |
| R_cell | cell radius | 8.8 µm = sphere of 627+2194 fL (same source) | placeholder (sourced) |
| N_pore | pores in the 2D slice | ≈ 80: pore spacing matching 2000 NPCs per cell (a model value in Andreu) over the nuclear sphere; our derivation | placeholder, swept |
| λ | FG cloud reach from envelope | 0.1 µm placeholder (about half of the ~200 nm importin localization in Sau et al. p. 827; not an FG measurement) | OPEN placeholder, swept |
| β_c, ε_c | cloud exclusion (passive) and binding (facilitated) strengths | sign from Raveh; strength swept, 0 = access only | OPEN, swept |
| g_min | minimal gap | 0.5 µm, no source (e_max ≈ 2.30). OPEN: 0.1 µm so the gap can reach the 100–200 nm regime (e_max ≈ 2.66) | placeholder; change pending PI |
| e | squeezing a/b | control variable, within bounds | swept |
| R₀ | unsqueezed pore radius | 13 nm default (bottom of Raveh's sweep) | placeholder, swept 13–22 |
| α, w | dilation per squeeze; spatial pattern | hypothesis | swept |
| P(MW,R) | Raveh Fig. 6C/D, passive and facilitated; valency 4 in the full model (Raveh p. 5), probably also in the cylinder (confirm) | `data/raveh_fit_params.csv` when the authors send it; until then the digitized file below | data |
| s | overall scale on P (Raveh's absolute scale is uncalibrated; also sets access vs crossing) | 1 default, sweep 0.1–10 (widen if needed) | swept |
| ℓ_zone, h | zone convention | 0.1 µm, 0.2 µm | placeholder, swept |
| τ | mean dwell | 10 ms (MINFLUX p. 823, quoting an earlier paper) | placeholder, swept |
| MW | cargo size | 27–67 kDa (Andreu constructs: 27, 34, 41, 47, 54, 67) | swept |
| η, T | viscosity, temperature | 0.92 mPa·s at 297.15 K (water; the consistent pair Raveh use, SI p. 18–19); D(27 kDa) ≈ 120 µm²/s. Real cytoplasm is more viscous, so sweep η × 1–4 | placeholder, swept |
| β_p, β_f, ε, P₀, m, n | v1 rule | fit at ONE reference radius (R₀) | fit (v1) |

Units: cell lengths µm; pore and cargo lengths nm or Å as stated; time s.
Raveh Fig. 6C/D numbers from the authors are not yet in the repo. Until they arrive, use
`data/raveh_fit_params_DIGITIZED.csv`, digitized from the figure (label every figure and result made from it
"DIGITIZED FROM RAVEH FIG. 6 (approximate)"). Slopes and their 95% CIs were measured off Fig. 6D pixel by pixel
(accuracy about ±0.03 in slope); P_at_27kDa was read off Fig. 6C against log gridlines (about ±40%).

```
radius_nm, mode,        slope_b, slope_ci_low, slope_ci_high, P_at_27kDa
13,        facilitated, -1.13,   -1.22,        -1.05,          3550
14.5,      facilitated, -1.04,   -1.13,        -0.95,          3960
16,        facilitated, -0.92,   -1.01,        -0.83,          4430
17.5,      facilitated, -0.84,   -0.90,        -0.78,          4940
19,        facilitated, -0.82,   -0.90,        -0.74,          5520
20.5,      facilitated, -0.74,   -0.80,        -0.68,          6170
22,        facilitated, -0.73,   -0.79,        -0.67,          6890
23.5,      facilitated, -0.68,   -0.71,        -0.65,          7700
25,        facilitated, -0.67,   -0.72,        -0.61,          8600
13,        passive,     -2.25,   -2.64,        -1.90,           224
14.5,      passive,     -2.26,   -2.42,        -2.13,           316
16,        passive,     -1.88,   -2.05,        -1.74,           447
17.5,      passive,     -1.70,   -2.06,        -1.38,           631
19,        passive,     -1.56,   -1.79,        -1.36,           891
20.5,      passive,     -1.52,   -1.68,        -1.39,          1259
22,        passive,     -1.42,   -1.62,        -1.25,          1778
23.5,      passive,     -1.36,   -1.54,        -1.21,          2512
25,        passive,     -1.25,   -1.35,        -1.18,          3548
```
R₀ = 13 nm (our choice, to revisit with the PI): squeezing only widens pores (R = R₀[1+α(e−1)w] with e ≥ 1, α > 0),
so data below R₀ is never used; starting at the bottom of the sweep gives the largest dilation range (up to +92%).
It also matches two arguments that a resting NPC sits at the selective end of this sweep: (a) FG density — the minimal
pore has 32 chains vs 216 in the full model at 27 nm, so matching density (ρ ∝ N/R²) needs ~10 nm, below the sweep;
(b) selectivity — the full model's passive slope is −2.94, steeper than any radius here (−2.25 at 13 nm). Both are our
arithmetic, not the paper's. Sweep R₀ (13–22 nm) and report how conclusions depend on it. If we later model pore
NARROWING (energy depletion, osmotic shock — not squeezing), R₀ must move up so there is room below it.

Notes: P in molecules/s/µM/NPC at MW = 27 kDa; a(R) = ln P_at_27kDa − b(R)·ln 27. P_at_27kDa is a straight line in
log10 P vs R (passive 2.35 → 3.55; facilitated 3.55 → 3.93), which is how it was read; the slopes are the measured
per-radius values, not a straight line. Passive CIs are wide at small radii, which is in the data, not an artifact.

`data/raveh_fit_params.csv` (one row per radius per mode; 9 radii: 13, 14.5, 16, 17.5, 19, 20.5, 22, 23.5, 25 nm;
2 modes: passive, facilitated):
```
radius_nm, mode, slope_b, slope_ci_low, slope_ci_high, P_at_27kDa
```
`slope_b` and its 95% CI are the log–log slope of P vs MW (Raveh Fig. 6D); `P_at_27kDa` is the value of the
fitted line at 27 kDa, in molecules/s/µM/NPC (Fig. 6C). The loader computes a(R) = ln P_at_27kDa − b·ln 27.
Optional later: `data/raveh_fig6c.csv` with the underlying points (radius_nm, mode, MW_kDa, P, ci_low, ci_high).

## 6. Verification

Code checks (pytest + NB02), pass criteria fixed before running:
- no pores → particles spread uniformly (area-weighted);
- circular cell, identical pores → N/C relaxes exponentially at the analytic two-compartment rate;
- well-mixed steady state: facilitated-cargo N/C → P_fac/P_pass, independent of s and τ;
- particle number conserved; halving Δt does not change results within statistical error;
- dwell shape: exponential vs fixed dwell with the same mean gives the same N/C(t) (expected with no congestion);
- e outside its bound raises an error.

v1 verification (NB01): fit β_p, β_f, ε, P₀ at ONE radius (R₀), then predict all other radii and the
log-log slopes vs radius (Raveh Fig. 6D) WITHOUT refitting, for m = 1 and m = 2. Pass criterion:
predicted slopes within Raveh's 95% CIs for most radii; report which m does better. Never fit m
continuously on the validation radii. State over which n the linear n·ε term is acceptable
(Raveh's valency data saturate at n ≥ 6).

## 7. Tasks in order

1. (human, not blocking) When the authors send Raveh's numbers, save them as `data/raveh_fit_params.csv` (format in section 5) and switch to it.
   Tasks 2–5 use the digitized file (section 5) until then.
2. `geometry.py` + tests.
3. `pore.py` (RavehTable + loader) + tests, using the digitized dataset (section 5) until the real file arrives.
4. `dwell.py`, `simulate.py` + NB02 sanity checks.
5. NB03: the three experiments × two cargo types × s sweep.
6. v1: `AnalyticRule` + NB01, then rerun NB03 with it.

## 7b. Reporting back

After each task, write a short `RESULTS.md` section (the user shares it with a reviewer who has not seen your code):
what was run (commands, seeds), the parameter values used (and which are placeholders), pass/fail of every check
against its pre-written criterion, the key figures, run time, and anything you assumed or changed that is not in this file.

## 8. Not in scope (stated limitations)

2D gives trends only, not absolute rates. No cytoplasmic NLS binding, so no NLS-affinity dependence
(needed before comparing to Andreu Fig. 4). No emergent congestion (a capacity rule may come later).
No Ran cycle. Importin α relocalization with stiffness (Andreu) is not modeled. w(θ) is hypothetical.
Dwell time is a placeholder. v0 covers one valency only. Later: 3D axisymmetric geometry,
simulation-derived pore tables (Raveh's npctransport), validation against Andreu and lab images.
