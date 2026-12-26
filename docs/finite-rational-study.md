# Finite rational chain-complex study

This is an independent exact algebra workbench for small synthetic vector
spaces over the rationals. It does not compute a metric on a physical
manifold, use the numerical geometry engine, or infer integer torsion.
The initial module preserves zero-dimensional domains and codomains,
performs bounded reduced row echelon elimination with explicit elementary
row steps, and returns no partial rank when the step or coefficient bound
is exceeded. The native suite checks all 729 ternary 2-by-3 matrices against
an independent exhaustive minor criterion.

The subsequent milestones add exact kernels and quotient representatives,
detached replay witnesses, independent verification, and a portable
source-only acceptance package. Entry magnitudes are bounded to 4096 bits
and dimensions to 32.
