"""Cross-model entropy-wall table (Kane-Winkler constructions + sequestered LVS), from the full two-bath history.
The earlier version of this script applied the decay-bath law D = 0.16 (g_R/g_*)(T_R/T_gen)^5 to every row; that law is
valid only where T_cross > T_gen (see paper Sec. 2) and overstated the dilution by up to 10 orders of magnitude for the G_2 rows.
The old script is kept in legacy/cross_model_table_attractor.py."""
import runpy
runpy.run_path('gen_twobath_tables.py', run_name='__main__')
