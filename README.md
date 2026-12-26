# Ceilings on Baryogenesis in Modulus-Dominated Universes: Entropy, Sphalerons, Axion Velocity and Dark Radiation

Code, data and LaTeX source for the paper by Vishal H. Thakur
(Department of Physics, Fergusson College, Pune, India; ORCID [0009-0008-8406-0508](https://orcid.org/0009-0008-8406-0508)).

* Paper (PDF): [`paper/entropy_walls_v3.pdf`](paper/entropy_walls_v3.pdf)
* LaTeX source: [`paper/entropy_walls_v3.tex`](paper/entropy_walls_v3.tex) (with `tab_*.tex` and `figures/`)
* arXiv: *to be added after posting*

The repository was previously titled *Entropy Walls and Sphaleron Windows in the Large Volume Scenario*; the name is kept so that links remain valid.

## What the paper does

A modulus that dominates the early universe erases any earlier baryon asymmetry. For each class of mechanism the paper gives a ceiling on the asymmetry that depends only on the modulus mass and width, and evaluates the ceilings in explicit LVS vacua.

1. **The budget.** The width to the axion is geometric (`Gamma_aa = m^3/(16 pi n M_Pl^2)` for `K = -n ln(T+Tbar)`; general formula in terms of the axion kinetic matrix), so every visible channel obeys `Br_X <= B_a^max Gamma_X/Gamma_aa` and the required baryon number per decay scales as `sqrt(Delta N_eff)`.
   A visible fermion pair of mass `M_X` supplies the asymmetry only if `M_X/m >= sqrt(R_min/(12 kappa_X^2))`, independently of the matter Kahler metric.
   The axion width is evaluated exactly for the volume and fibre moduli of explicit Swiss-cheese and K3-fibred LVS vacua, and in closed form for product no-scale Kahler potentials.
2. **Entropy wall.** The plasma has two baths: an asymmetry in the decay bath is diluted as `T_R^5`, one in the pre-existing bath by a plateau `~ 20 sqrt(c_Gamma) m/M_Pl`.
3. **Sphaleron window** with the lattice rate; conversion efficiencies `eta_B`, `eta_L`.
4. **Kinetic bound** `F <~ 4e10 GeV` on axion-driven, sphaleron-mediated mechanisms, evaluated on the full history of ten explicit vacua.
5. Application to LVS channel by channel, with BBN imposed; Affleck-Dine baryogenesis checked against the validity of the effective theory.

**Current version:** `paper/entropy_walls_v4.tex` (revised). The v3 files are kept for history.

## Layout

    paper/   entropy_walls_v3.tex, entropy_walls_v3.pdf, tab_*.tex (generated), figures/*.png
    code/    scripts and the JSON data they use; amplitude_check/ is exploratory and not used in the paper
    requirements.txt, LICENSE, CITATION.cff, CHANGELOG.md

## Reproducing the results

    pip install -r requirements.txt
    cd code && ./make_all.sh          # ~5 min, uses the stored vacua
    FULL=1 ./make_all.sh              # also re-solves the vacua, the decay-width scans and the K3 axion widths (~35 min)

`make_all.sh` runs `test_twobath.py` first (closed forms of the paper against the numerical solutions; it must pass) and ends by compiling the paper.

| Script | Produces |
|---|---|
| `universal_budget.py` | check of `Gamma_aa` against the stored reheating temperatures; `R_min`, the minimal visible-to-axion width ratio |
| `visible_mass_bound.py` | minimal visible fermion-pair mass and modulus sensitivity (paper Table 7); gaugino and higgsino versions |
| `product_kahler_width.py` | closed-form axion width for product no-scale Kahler potentials; cross-check against the general formula (agreement 1e-9); families table |
| `axion_mass_check.py` | the light-axion assumption: instanton-induced axion mass vs the limit from being relativistic at recombination |
| `uplift_check.py` | anti-D3 uplift of the explicit vacua to Minkowski space: shifts of the modulus mass and of the budget numbers (axion width unchanged) |
| `ceilings_map.py` | the map of ceilings: largest Y_B/Y_obs per mechanism class vs volume (`paper/figures/fig_ceilings.png`) |
| `corridor_benchmark.py` | near-threshold phase-space limit: smallest eps_CP for which a visible pair with the natural sensitivity can supply the asymmetry |
| `k3_axion_width.py` | exact axion width of the light K3-fibre mode (`2.5 x` the volume-modulus value) and of the K3 volume eigenstate (`2.0`) in the three explicit vacua |
| `dr_baryo.py`, `make_dr_outputs.py`, `darkrad.py` | Boltzmann history with a hidden fluid; required `epsilon` vs `Delta N_eff`; higgsino-chain bound for `eps_CP = 1e-3` and `1` (`paper/tab_dr.tex`, `fig_drbaryo.png`) |
| `twobath.py`, `gen_twobath_tables.py`, `barrier.py`, `robustness.py` | two-bath solver and dilution laws; LVS barrier (`r_i <= 0.025`); sensitivity to `c_Gamma`, `r_i` |
| `sequestered_channels.py` | no-scale power laws `Gamma_ff/Gamma_aa = 72 (m_f/m_Phi)^2`; sequestered channel table |
| `gen_effic_eps.py`, `make_tables2.py`, `make_tables_ad.py`, `make_figures.py` | efficiencies, tables and figures of the paper |
| `scan_lvs.py`, `seq_vacua.py`, `k3geom.py`, `k3explicit.py`, `k3scan.py` | Swiss-cheese and K3-fibred vacua |
| `lvs_decay_widths*.py`, `higgs_sector.py` | decay widths and Higgs-sector couplings from the supergravity data |
| `ad_sim3.py`, `ad_scan_Mstar.py` | Affleck-Dine charge efficiency and operator-scale scan |

## Verification status (this revision)

Re-run and agreeing with the manuscript: `make_all.sh` (fast path, end to end: every `tab_*.tex` and figure is regenerated identically and the paper compiles); `test_twobath.py`; `universal_budget.py` (`Gamma_aa` reproduces the stored `T_R` with `g_*` within the uncertainty of the approximate `g_*(T)`);
`product_kahler_width.py` (closed form vs finite differences, 7e-10); `k3_axion_width.py` (K3 fibre `2.500, 2.497, 2.498`, volume eigenstate `2.000, 2.001, 2.000`, in units of `m^3/48 pi M_Pl^2`);
`visible_mass_bound.py`; `make_dr_outputs.py` (higgsino-chain bound re-based on `eps_CP = 1e-3` and `1`).
The `FULL=1` path was re-run: `scan_lvs.py` and `seq_vacua.py` reproduce the stored vacua exactly, `lvs_decay_widths_scan.py` reproduces the decay widths of the paper's Table 5, and `higgs_sector.py` reproduces `higgs_sector_values.json`.
Not re-run in this revision: `amplitude_check/` (not used in the paper).
Numbers typed in the text outside the generated `tab_*.tex` come from the scripts above; see `CHANGELOG.md`.

## Assumptions

Lattice sphaleron-rate fit, approximate `g_*(T)`, parametrised decay width `c_Gamma`, `r_i <= 0.025` (barrier-limited), AdS vacua with `W_0 = 1`, a primordial bath above `T_i`;
the budget requires a light axion with non-vanishing geometric coupling (it does not apply to moduli whose axion is stabilised with them, or to canonical Kahler potentials). See the Discussion and section 6.5 of the paper.

## Citation

See `CITATION.cff`. License: MIT (`LICENSE`).
