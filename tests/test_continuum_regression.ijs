load 'tests/test_framework.ijs'
load 'atmos/continuum.ijs'

cocurrent 'base'
suite_begin 'Spectral continuum hull regression'

w=: 0 1 2 3
r=: 0.8 0.2 0.8 0.7
h=: w albedo_continuum_upper_convex_hull r
'The hull stays on a four-element vector' assert_equal (# h); 4
'An interior hull vertex does not scan past the last wavelength' assert_near h; 0.8 0.8 0.8 0.7; 1e_12
ratio=: w albedo_continuum_remove_continuum r
'Continuum normalization preserves the absorption dip' assert_near ratio; 1 0.25 1 1; 1e_12

irregular=: 0 1 3 6 albedo_continuum_upper_convex_hull 0.7 0.3 0.85 0.6
'Interpolation uses the actual wavelength spacing' assert_near irregular; 0.7 0.75 0.85 0.6; 1e_12

two=: 0 5 albedo_continuum_upper_convex_hull 0.6 0.8
'Two bands retain both endpoints' assert_near two; 0.6 0.8; 1e_12

monotone=: 0 1 2 3 albedo_continuum_upper_convex_hull 0.2 0.5 0.7 0.8
'Monotonically increasing concave data can use every vertex' assert_near monotone; 0.2 0.5 0.7 0.8; 1e_12

suite_end ''
