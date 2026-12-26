#!/bin/sh
# Regenerate every history-dependent table and figure of paper/entropy_walls_v3.tex.
# Fast path (default, ~5 min): uses the stored vacua (lvs_explicit.json, seq_vacua.json, k3_explicit.json).
# Full path:  FULL=1 ./make_all.sh  also re-solves the vacua (110-digit solver) and the decay-width / Higgs-sector scans (~30 min).
set -e
cd "$(dirname "$0")"
if [ "$FULL" = "1" ]; then
  python3 scan_lvs.py            # ten Swiss-cheese vacua -> lvs_explicit.json
  python3 seq_vacua.py           # vacua in the sequestered window -> seq_vacua.json
  python3 lvs_decay_widths_scan.py
  python3 higgs_sector.py
  python3 k3_axion_width.py      # exact axion width of the K3-fibre and volume modes (~5 min)
fi
python3 barrier.py             # LVS barrier height vs initial energy -> barrier.json (r_i <= 0.025)
python3 test_twobath.py        # closed forms vs numerics (must pass)
python3 gen_twobath_tables.py  # two-bath history for the vacua, cross-model and sequestered rows -> twobath_results.json
python3 gen_effic_eps.py       # eta_{B,L}(T_R) and epsilon(V) -> effic_eps.json
python3 sequestered_channels.py  # power-law check vs exact F-terms; sequestered channel table -> paper/tab_seqch.tex
python3 dr_baryo.py           # dark radiation vs required baryon number per decay; higgsino-chain bound -> dr_baryo.json
python3 shower_yield.py        # pairs from final-state showers -> paper/tab_shower.tex
python3 ad_scan_Mstar.py       # Affleck-Dine operator-scale scan
python3 robustness.py          # sensitivity to c_Gamma and r_i -> robustness.json
python3 make_tables2.py        # paper/tab_*.tex (dilution, blow-up axion, cross-model)
python3 make_tables_ad.py      # paper/tab_ad1.tex, tab_adzeta.tex, tab_rob.tex
python3 make_dr_outputs.py     # paper/tab_dr.tex, paper/figures/fig_drbaryo.png
python3 make_figures.py        # paper/figures/fig_{dilution,eff,eps,admap}.png
python3 universal_budget.py    # Gamma_aa check against stored T_R; R_min (Sec. 6.5)
python3 visible_mass_bound.py  # metric-independent bound on visible fermion pairs (Table 7 of the paper)
python3 product_kahler_width.py  # closed form for product no-scale Kahler potentials (Table 8)
python3 ceilings_map.py        # map of the ceilings (Fig. in the Discussion)
python3 corridor_benchmark.py  # near-threshold limit on eps_CP (Table in Sec. 6.5)
python3 axion_mass_check.py    # the light-axion assumption (Sec. 6.5)
python3 uplift_check.py        # Minkowski uplift of the explicit vacua (Sec. 6.1)
cd ../paper && pdflatex -interaction=nonstopmode entropy_walls_v3.tex >/dev/null && pdflatex -interaction=nonstopmode entropy_walls_v3.tex >/dev/null
echo "paper/entropy_walls_v3.pdf written"
