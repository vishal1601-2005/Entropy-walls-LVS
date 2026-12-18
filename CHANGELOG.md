* Prior art for the plateau dilution: Apers-Conlon-Copeland-Mosny-Revello (JCAP 08 (2024) 018) give the (Gamma/m)^(1/2) dilution of a pre-existing relic for an O(1) radiation fraction; cited; our additions are the r_i dependence, the LVS barrier bound r_i <= 0.025 and the crossover to the decay bath.
## Map of ceilings and near-threshold limit
* `ceilings_map.py`, Fig. (Discussion): largest Y_B/Y_obs per mechanism class vs volume.
* `corridor_benchmark.py`, Table (Sec. 6.5): including the phase space of the pair, a visible pair with natural sensitivity supplies the asymmetry only for eps_CP >~ 1e-4 (smallest volume) to 2e-3 (largest); the earlier mass bound is a necessary condition only.

## Reframing
* Retitled "Ceilings on Baryogenesis in Modulus-Dominated Universes: Entropy, Sphalerons, Axion Velocity and Dark Radiation"; abstract and introduction organised by ceilings per mechanism class; credit for the maximal-rotation (axiogenesis) bound added; the implication for the superpartner scale stated in the Discussion.

## Prior art and numbers audit
* Prior art added (Sec. 1): Allahverdi-Cicoli-Dutta-Sinha (JCAP 10 (2014) 002) derived the dark-radiation constraint on the visible width for dark matter; Allahverdi-Dutta-Sinha (PRD 83, 083502) and Dhuria-Hati-Sarkar (arXiv:1508.04144) treat modulus branching into a baryogenic sector with the branching ratio as a parameter. Abstract no longer claims the axion width as new.
* Numbers audit: |mu_GM| range 4e5-8e6 GeV (was 3e5), exponent range p >~ 25-530 (higgsino) / 30-640 (gaugino).

* Bibliography: every reference now carries a title, each checked against an arXiv/ADS/publisher page (two titles first written from memory were wrong and were corrected).

## Assumption checks and FULL=1
* `code/axion_mass_check.py`: the volume-modulus axion is lighter than the recombination limit by ~10^(4e5) orders of magnitude (Sec. 6.5).
* `code/uplift_check.py`: Minkowski uplift of the three benchmark vacua: V x1.31, c_m x0.745, Gamma_aa unchanged, M_min x0.80 at fixed V (Sec. 6.1).
* `FULL=1` re-run: vacua identical to stored, decay widths = Table 5, Higgs sector = stored values.

## Final checks before submission
* Full fast-path `make_all.sh` run end to end on a clean copy: all generated tables and figures identical to the shipped ones.
* Corrected the budget cross-check in Sec. 6.5: eq. (kappaX) with the exact mu and m gives 4.4e-5, 1.3e-5, 3.8e-6 z0^2 (was misquoted as 4.9e-5 at V = 1.2e7); the check is now printed by `visible_mass_bound.py`.
* Corrected the description of Kane-Winkler's hidden-sector chain, the eps_CP of their Eq. (47) (f_2 = 0.2 included) and the attribution of the KKLT/heterotic axion statement.
* Fixed bibliography: Cicoli-Cotellucci-Otsuka authors and arXiv number, split multi-work items.

## Submission version
* Abstract shortened to about 200 words (no displayed formulas; fits on page 1 as the JCAP guidelines require).
* The explicit CP-asymmetry amplitude calculation (old Appendix D), its Fig. 4 and the claims that rested on it are removed from the paper; `code/amplitude_check/` is kept as exploratory and is not used. The paper now states results for `eps_CP = 1e-3` (generous benchmark) and `eps_CP = 1` (absolute maximum).
* Higgsino-chain bound re-based on `eps_CP = 1e-3`: `eps_max` and `z0_min` in `tab_dr.tex`, `fig_drbaryo.png`, and the gaugino-chain numbers in Sec. 6.5(i) updated (`make_dr_outputs.py`, `test_twobath.py`).

# Changelog

## v3 (this revision)

### New
* `code/twobath.py`: Boltzmann solver started at `H = m` in a pre-existing radiation bath (previous solvers started on the
  decay-bath attractor at 3 TeV). Analytic results: `D_ss = (16/75) kappa_Y (g_R/g_*) (T_R/T)^5`,
  `D_tr = (4/3) kappa_Y ((1-r_i)/r_i) T_R/T_i ~ 2.6 sqrt(c_Gamma) m/M_Pl`, `T_cross = 0.28 T_R^{4/5} (m M_Pl)^{1/10}`.
* Paper Sec. 2: two-bath dilution law, consequence for pre-oscillation asymmetries (`V < 6e5` for any source).
* `code/seq_vacua.py`: explicit vacua in the sequestered window (previously interpolated).
* `code/test_twobath.py`, `code/make_all.sh`; generated `paper/tab_*.tex`; figures now produced from code (no typed-in points).

### Literature gaps closed (v3.3)
* Added Allahverdi-Cicoli-Muia (arXiv:1604.03120, Affleck-Dine baryogenesis in sequestered type IIB models, lightest modulus as final reheater, split SUSY,
  displacement ~0.1 M_Pl) and Cicoli-Cotellucci-Otsuka (JHEP 01 (2024) 059, sequestered string models imply split supersymmetry). The paper now states that
  0.1 M_Pl is ~1.5e3 M_s at V = 1e7 (field-range question not settled), that we have not reproduced their analysis, and that sfermion-pair / light-Higgs decays
  (unsuppressed when open) are not covered by the dark-radiation bound, so it concerns the gaugino and higgsino chains only.
* Sequestered channels (`code/sequestered_channels.py`, paper Sec. 'Power-law structure'): with `F^{T_SM}=0`, `f = delta S + kappa T_SM` (Aparicio et al. 2014)
  the gaugino and higgsino masses scale as `V^-2` and scalar masses squared as `V^-3`, so `d_phi m_f = sqrt(6) m_f/M`, `d_phi m_s^2 = 3 sqrt(3/2) m_s^2/M`.
  The exact F-term widths of `higgs_sector.py` reproduce these to 3% (`kappa_mu = 2.49-2.52`, `kappa_H = 3.61-3.65`). Hence
  `Gamma(Phi->ff)/Gamma_aa = 72 c^2/(c_m^2 V)` for `m_f = c M_Pl/V^2` (`<= 3e-4` for `c <= 10`): the sequestered gaugino chain is closed by >= 2e3 in epsilon.
  Sfermion pairs are closed in the generic local split case (`c_s - 1/3 > 1.4e-3`); a light Higgs could dominate the width (`Gamma/Gamma_aa ~ 5e2`, estimate).
  Not done: explicit `d_phi M_{1/2}` (needs dilaton stabilisation), light-Higgs width with the tuned eigenvector, comparison with the Affleck-Dine analysis of Allahverdi-Cicoli-Muia beyond the field-range remark.

### Dark radiation and the baryon asymmetry (new)
* `code/darkrad.py`, `dr_baryo.py`: Boltzmann history with a hidden fluid; `Delta N_eff = (43/7)(10.75/g_*)^{1/3} B_a/(1-B_a)` verified (4-13% for `T_R > 2 GeV`).
  Since `Gamma_aa = m^3/48 pi M^2` is universal, `T_R ∝ B_a^{-1/2}` and the required baryon number per visible decay is
  `eps_req = eps_0(V) sqrt(B_a)/(1-B_a)^{1/4}` (verified to 8%; `eps_0 = 4.7e-4, 1.1e-3, 2.2e-3` at `V = 1.2e7, 4.5e7, 1.7e8`).
* Bound on any visible chain: `Br_X <= B_a^max Gamma_X/Gamma_aa`. Higgsino chain: `eps_vis <= 2 eps_CP (Gamma_hh/Gamma_aa) B_a/(1-B_a)`;
  for `z0 = 1` it is `1e4-1e6` below `eps_req` (`eps_CP = 1.3e-3`) and `16-1.2e3` below even for `eps_CP = 1`; it reaches `eps_req` only for `z0 >~ 1.1e2-9.6e2`.
  This does not depend on the (unresolved) CP-asymmetry amplitude beyond `eps_CP <= 1`.
* Corrected: the earlier text "`z0 >~ 1e2` needed for `Br_hh ~ 0.4`" used `Br ~ Gamma_hh/Gamma_aa`, i.e. ignored that dark radiation forces `Gamma_tot >= Gamma_aa/B_a^max`
  (it is `z0 >~ 3e2-1.4e3`), and the statement that the open corner needs a tuning "at the level `V^{-1}`" (it needs a cancellation at the `1e-3-1e-4` level).

### Initial energy of the modulus (new, changes numbers)
* `code/barrier.py`: along the valley `tau_s(V)` the LVS barrier is `Delta V = (0.074-0.076) m^2 M_Pl^2` at every volume
  (reduced potential, checked against the full N=1 potential to 1e-6). A Planckian shift of the canonical field toward larger volume
  stores `0.066 m^2 M_Pl^2` (below the barrier); toward smaller volume `7.6-7.8 m^2 M_Pl^2` (about 100x the barrier, i.e. overshoot).
  Hence `r_i <= 0.025`, a factor 6.7 below the harmonic estimate `r_i = 1/6` used previously. All `r_i`-dependent results were regenerated:
  `D_tr ~ 20 sqrt(c_Gamma) m/M_Pl` (was 2.6), `T_cross = 0.19 T_R^{4/5} (m M_Pl)^{1/10}` (was 0.28),
  pre-oscillation asymmetries survive for `V < 1.6e6` (was 6e5), AD: `zeta=1` `V < 2.2e6` (was 5.9e5), `|phi_0|=M_s` `V < 2.9e4` (was 1.1e4),
  `M_* = M_s` `V < 6.7e3` (was 2.8e3). Statements that "`Delta = M_Pl` is the conservative choice" were wrong in direction: smaller `r_i` weakens the dilution.
* `code/robustness.py`: the headline limits over `c_Gamma = 0.3-550` and `r_i = 2.5e-4 - 0.025` (paper App. E). The blow-up-axion exclusion holds in all
  variants (`Y_B^max <= 4.3e-13`); the largest volume limit anywhere in the table (`5e8`) is far below the `V ~ 1e15` of TeV-scale gravitino masses.

### Corrected numbers (previously stale)
* Cross-model table: dilution at 131.7 GeV was computed with the decay-bath law for every row. Now from the full history:
  IIB `1e-12..8e-10` (was `2e-16..8e-10`), heterotic `3e-12..3e-10` (was `9e-14..3e-10`), G2 `7e-14..3e-12` (was `8e-26..2e-16`).
  `eta_L`: G2 `2e-15..9e-12` (was `1e-21..6e-14`); sequestered LVS upper end `~1e-3` (was `0.02`, which is the value at `T_R = 100` GeV).
* Sequestered LVS: `T_R = 0.2-50` GeV (was `0.4-54`); required `epsilon = 1.5e-4, 3.5e-4, 5.8e-4` at `V = 1.5e7, 5e7, 1.6e8`
  with minimum `1.2e-4` near `1.1e7` (previous text gave `1.3e-4` at `1.5e7` together with "minimum `2e-4` near `3e7`", which is inconsistent).
* Blow-up axion: `Gamma_rho/H(T_*) >= 2.3e3` used the radiation-dominated `H`; on the full history it is `>= 50`. The kinetic bound evaluated along
  the full history gives `Y_B^max <= 4e-13` in all ten vacua (new table).
* `F_s` coefficient: `2.3e16/sqrt(V)` (explicit vacua, `N_SM = 2.1`) versus `4.0e16/sqrt(V)` (`alpha_W^-1 = tau_s = 25`); both stated.
* Classification case (C) of axions: threshold `Gamma_a >> 4H`, not `Gamma_a ~ H`.
* BBN intersected with baryon-violating decays: viable range `V < 1e9`, `5e-7 < epsilon < 2e-3` (earlier statements of larger volumes ignored BBN).
* Efficiencies at `T_R < 1 GeV`: decay-bath values are not attained by a light modulus; full-history `|eta_L|` is larger but still negligible.

### Added caveats
* Reheating above `T_i` before the modulus oscillates is assumed for statements about the pre-existing bath.
* The Higgs-boson channel (`Gamma_HH/Gamma_aa ~ 4e3-9e3 z0^2`) would make `c_Gamma ~ 3e2-7e2 z0^2`; `epsilon_req ∝ c_Gamma^{-1/2}`.
* Appendix D (explicit CP-asymmetry amplitude) is marked as not independently confirmed; the conclusions are stated for both signs.

### Archived
* `paper/main.tex` -> `paper/archive/main_v1.tex`; `entropy_walls_revised.tex` -> `paper/archive/entropy_walls_revised_v2.tex`;
  macro files `numbers*.tex` and old tables/figures -> `paper/archive/v1_data/`.
* Attractor-only `make_figures.py`/`cross_model_table.py` -> `code/legacy/`.
* New Sec. 6.5 "The dark-radiation budget beyond LVS" with `code/universal_budget.py`: general axion width for K = -n ln(T+Tbar), budget inequality, and the minimal visible-to-axion width ratio R_min.
* Fixed exponent in the Table 6 caption: eps_max/eps_req goes as sqrt(B_a)(1-B_a)^(-3/4), not (+3/4).
* `code/k3_axion_width.py`: exact axion width of the light K3-fibre mode (Gamma_aa = 5 m^3/96 pi M^2 = 2.5 x volume case, all three explicit vacua) and of the K3 volume eigenstate (2.0, not the single-field 1.5).
* `code/visible_mass_bound.py` + Table "tab:mbound": metric-independent bound M_X/m >= sqrt(R_min/(12 kappa^2)) on any visible fermion-pair channel; reproduces the explicit Giudice-Masiero result (kappa_mu = 2.5). Abstract now says "for TeV-scale masses".
* Paper retitled "The Dark-Radiation Budget of Baryogenesis in Modulus-Dominated Universes"; abstract, introduction and "what we add" rewritten around the budget. Gaugino chain restated with the metric-independent bound (c_min, M_min for eps_CP = 1 and 1e-3).
* `code/product_kahler_width.py`: closed-form axion width for product no-scale Kahler potentials, Gamma_aa = (m^3/32 pi M^2) sum_{massless} u_i^2; dilation of N_a large cycles gives N_a m^3/48 pi M^2 (predicts the exact K3 volume value 2.0); M_X,min scales as r^(1/4). New "Other compactifications" paragraph and Table "tab:families" in Sec. 6.5.
* Kane-Winkler check (arXiv:1909.04705): their axion width, Eq. (18), equals our n-formula; their KKLT/heterotic axion partners are heavy and their G2 meson has a canonical Kahler potential (axion decouples), so the budget does not apply to them. CP benchmarks corrected: eps_CP <~ 3e-4 (MSSM), ~1e-2 sin 2phi12 (hidden bino fed through higgsinos); tables/text now give 1, 1e-2, 1e-3, 3e-4. Added ref Higaki-Nakayama-Takahashi.
