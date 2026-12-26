# CP asymmetry of heavy Majorana-fermion decays in modulus-dominated baryogenesis

Code for section 7 and appendix E of *Baryogenesis in Modulus-Dominated Universes: Ceilings, a Dark-Radiation
Budget and the CP Asymmetry* (V. H. Thakur). It computes the CP asymmetry of a heavy Majorana fermion `X`
decaying to three (anti)quarks through scalars (squarks), in two regimes:

| regime | script | result |
|---|---|---|
| squarks **heavier** than `X` (contact limit) | `eps_cp_heavy_scalar.py` | `eps_V = |z|^2 w^2 F(rho) sin(theta)`, closed form `F` in `closed_forms.py`, `F_max = 3.15e-3` at `rho = 0.265` |
| squarks **lighter** than `X` (on shell) | `eps_cp_onshell.py` | `eps = |z|^2 E(rho, m) sin(theta)`; `8 pi E(rho,0) = f_V + g_S/2` |

`w = M_X/m_sfermion`, `rho = M_Y/M_X` (`Y` = the lighter or exchanged Majorana fermion), `m = m_sfermion/M_X`.

## Quick start
```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
make test       # 18 checks, about 15 s, exits non-zero on failure
make figures    # regenerates figures/fig_F.png, fig_feas.png, fig_res.png, fig_map.png
```
Run all scripts from this directory (they import each other).

## Files
- `eps_cp_heavy_scalar.py` - two-component spinors (Dreiner-Haber-Martin conventions), self-tests, unitarity-cut
  integral for the contact regime. `python3 eps_cp_heavy_scalar.py` prints the scan of `F(rho)`.
- `closed_forms.py` - closed-form `F(rho)`, and the textbook leptogenesis functions `g_S`, `f_V`.
- `eps_cp_multiflavour.py` - three spectator flavours with tree cross-terms. Shows `N = F D` (Fierz identity) and
  the zero mode of `D` (Schouten identity).
- `check_leptogenesis_normalisation.py` - reproduces the textbook leptogenesis vertex function (ratio 1.0000) and
  self-energy function (ratio 1/2, the SU(2) multiplicity). This validates the unitarity normalisation.
- `eps_cp_onshell.py` - on-shell regime with a massive scalar.
- `run_all_checks.py`, `make_figures.py`, `Makefile`.

## What is validated
1. Spinor construction: Dirac equation, Majorana relation, spin sums, tree-level spin sum `(M_X^2 - s_23) s_23`.
2. Closed form vs numerical integration over the full phase space: better than 0.2% (ratio 1.0002 to 1.0011 at rho = 0.1, 0.3, 0.5).
3. Unitarity normalisation vs textbook leptogenesis functions (see above).
4. `Im N = 0` to 1e-16 (time reversal) and the Schouten zero mode.

## What is NOT validated (see the paper's section 7.7)
- The model is a toy: colour factors absorbed in the couplings, one chirality structure, singlet fermions.
  Expect O(1) corrections for the MSSM.
- The crossover `m_sfermion ~ M_X`, where neither the contact nor the two-body treatment applies.
- On-shell regime: `rho < m` (real cascade `S -> d Y`) and `0.8 < rho < 1.25` (s-channel pole, i.e. the resonant
  self-energy topology) are excluded; the resonant CP phase for a concrete spectrum is not computed.
- No independent MSSM-level cross-check (e.g. FeynCalc) yet.

## Citation
V. H. Thakur, *Baryogenesis in Modulus-Dominated Universes: Ceilings, a Dark-Radiation Budget and the CP
Asymmetry* (2026). Please also cite the standard references for the methods used: Covi-Roulet-Vissani (1996),
Pilaftsis-Underwood (2004), Dreiner-Haber-Martin (2010).

MIT licence.
