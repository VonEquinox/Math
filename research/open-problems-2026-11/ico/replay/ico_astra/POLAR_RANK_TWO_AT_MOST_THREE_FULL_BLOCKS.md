# Six-dimensional polar, total residual rank exactly 2: at most THREE full local blocks

This strictly improves the five-target test. Select any four of the twelve pentavalent targets whose two genuine local residuals are independent. Because the total row space is two-dimensional, the kernels of these four local pairs are the SAME signed projective line L, the full residual's common kernel. All source vertices used in their four original columns therefore lie on L, and their whole height belongs to Γ0. Other local blocks, including any other failures, are completely unrestricted. If at least four full blocks existed any of their four-subsets would satisfy this necessity.

Reuse precisely the signed-line portion of the exact four-point cone census. It includes all 495 possible physical choices in ten H3 orbits. Allow singleton/actual opposite-pair marks only; a geometric three-slot positive circuit cannot lie on a line. There are at most five marked slots total. The source forests have five slots, except for the true physical central square's four-slot K2,2. The known Γ0 joint-height equations apply whether or not other target blocks outside these four vanish: they are enforced on the marked slots by the common kernel line. For each joint height cone and each of its possible compatible faces, take the union of its marked slots' allowed cells outside the four. Maximalize this union by inclusion; a smaller true union cannot help the outside labels. This yields the following counts by actual physical orbit; the sole four-slot cube-face alternative is separate:

|physical indices | physical placements | five-slot maximal joint traces | four-slot traces|
|---|---:|---:|---:|
|(0,2,4,6)|15|3|1|
|(0,2,4,8)|60|14|0|
|(0,2,4,12)|60|14|0|
|(0,2,4,16)|60|27|0|
|(0,2,4,18)|60|3|0|
|(0,2,8,10)|60|35|0|
|(0,2,8,12)|60|14|0|
|(0,2,8,16)|30|34|0|
|(0,2,8,23)|60|15|0|
|(0,2,18,23)|30|1|0|
|total|495|160|1|

At each five-slot trace, every original positive cell not in that trace must be met by one of six outside labels. At the four-slot central square, recover the unique actual four shapes first, then force all 660 original cells at which its normalized contribution cannot suffice. Here there are seven outside labels. In every case allow these outside labels to be **ordinary arbitrary nonnegative rank-one matrix supports**, with no rank, geometry, Γ_D or numerical condition except that they cannot touch an original zero. Therefore if the corresponding pure binary set-cover instance cannot be filled, even all the other as-yet-unrestricted local failures cannot repair it. The CNF booleans are the row and column indicators of each outside support; positive residual cells have some label active in both. Maximalization is safe for this pure qualitative relaxation. Verified zero-cross fooling sets anchor distinct labels to remove only their names. For all 161 resulting formulas CaDiCaL outputs UNSAT, and the emitted DRAT certificates were checked individually by DRAT-trim. A second pass rebuilt every CNF and checked every saved proof again: four shards 22+50+28+61=161, covering 135+150+120+90=495 physical placements. No solver timeout was counted.

Conclusion: in an eleven-vertex six-dimensional section outer for the polar, if the full residual rank is 2 there can be at most three rank-2 local blocks. Since at least four local blocks genuinely fail in total, at least one has rank one. This does not exclude higher rank-three global residuals; it does not decide xc(P).
