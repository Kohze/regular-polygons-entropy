# Numerical supplement

All CSVs are comma-separated with one header row. The calculations use mpmath at 65 decimal digits of working precision. Exports retain up to 50 significant digits. These are floating-point diagnostics. Recompute from the script for full working precision, especially when subtracting nearly equal entropies. Values near zero on symmetric polygons can reflect roundoff.

## Files

| File | Rows | Contents |
| --- | ---: | --- |
| table.csv | 3 | The three data columns of Table 1 at each vertex budget, rounded to six decimal places |
| polygons.csv | 39 | Shapes, parameters, entropy, defects and ratios |
| vertices.csv | 2,620 | Centered coordinates and sampling probabilities |
| cuts.csv | 139,764 | Every unordered pair of gaps in every configuration |
| regular.csv | 4 | Regular polygon values and scaled cubic correction through k = 2048 |
| constants.csv | 6 | Constants and coefficients used in the experiments |
| verification.txt | — | Captured console output of the working-precision calculations |

## Coordinates and quantities

Join polygons, vertices and cuts on the text field `id`. Indexing starts at zero. The perimeter is 2π. All angular probabilities are measured in turns.

- `budget` is k. `vertices` counts actual vertices. `A` and `B` are the angular and positional defects in Eq. (1.1).
- `N` is the entropy of the normal law. `N_regular` is its value for the regular polygon with k vertices, where this law is optimal. `scaled_gap` is k² times their difference. `ratio` divides the scaled gap by A + B. It is undefined and blank for the regular control.
- `upper_ratio` is reported only for the segment family and replaces N by the upper bound π. For those rows the last two columns bracket the optimized ratio.
- In vertices.csv the vertex at `index` has Cartesian coordinates `x,y` and exterior-angle probability `probability`. The order is counterclockwise. The centroid weighted by those probabilities is zero.
- In cuts.csv each pair i < j identifies a cut enclosing the vertices i through j − 1 up to complement. The column `probability` sums those vertex probabilities. The line measure `mass` sums to π for each polygon. Summing mass times `entropy_bits` recovers N.
- In regular.csv, `scaled_cubic` equals k³ times the regular value minus its constant and quadratic terms, with both subtractions taken before multiplication.
- In constants.csv, `kappa` and `cubic` occur in Eq. (1.3), `lambda_2` and `d_star` in Section 8, `quartic` in Proposition 11 and `segment_limit` in Section 9.

## Polygon families

| Family | Parameter convention |
| --- | --- |
| regular | Regular k-gon. No parameter. |
| padded | Regular polygon with k − 1 vertices, compared against budget k. No parameter. |
| alternating | Relative change of alternating normal interval lengths on the disk tangent construction |
| mode2 | Perturbation amplitude on the initial unit-radius polygon. The amplitude in Section 8 after perimeter normalization is this parameter times the regular circumradius. Table 1 uses 1e-14. |
| one | The initial unit circle vertex at index zero moves out radially by the parameter divided by k². |
| tangent | Fixed support deformation δ = 1/4 from Proposition 11 |
| segment | The weight 1/k of the regular polygon in the Minkowski sum of Section 9 |

The additional diagnostic ratio in verification.txt compares the scaled gap to a leading expression. For the padded case the denominator is aπ²(A+B)/3. For the other three small perturbations it is aπ² times mean squared width error plus a coefficient times mean squared tangential displacement. The coefficient is λ₂ for mode2 and a for the other two. Here a = κ/4. The thresholds used for checks are empirical tolerances and do not enter the proofs.
