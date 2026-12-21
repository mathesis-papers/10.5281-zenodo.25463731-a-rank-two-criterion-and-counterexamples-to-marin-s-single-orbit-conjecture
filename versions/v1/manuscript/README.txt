A rank-two criterion and counterexamples to Marín’s single-orbit conjecture for twisted Schur polynomials
Haobo Ma and Wenlin Zhang, CC BY 4.0

Build with Tectonic 0.17.0 by running
    tectonic note.tex
The bibliography is embedded. For a fixed PDF date set SOURCE_DATE_EPOCH=1797638400.

Theorem 1 gives the rank-two criterion. Corollary 2 gives the family.
Corollaries 3 and 4 concern extremal coefficients and restriction multiplicity.
The Lean declaration TwistedSchurSingleOrbitRefutation.result proves the
negation of the universal orbit assertion at the seed.
https://github.com/the-omega-institute/trureturing/blob/f27b89acdf92c31cde44f94a761656b3b1539c04/D5/S3/Geometry/NewtonPolytopes/TwistedSchurSingleOrbitRefutation.lean#L691

Run python3 verify.py with Python 3.9 or newer and compare its output with
check-output.txt. Only the standard library is used. For r=2, t=2 through 5,
beta_1 at most 12 and beta ending at zero, the script selects all strictly
decreasing tuples with all residues present and distinct adjacent sums.
After dividing out the frozen Fourier determinant it computes exact integer
coefficient maps. It checks the hull against the deletion formula, the orbit
test and the absolute vertex coefficients. Further checks cover the twelve
seed deletions, the 33-term quotient by convolution, the three seed hulls,
numerator dilation and five directions at s=1,2,4,7, and vanishing at s=3.
All general statements are proved in the text.
