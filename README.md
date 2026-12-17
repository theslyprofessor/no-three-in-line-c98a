# C_98a: Asymptotic Lower Density in the No-Three-in-Line Problem

## Certified Lower Bound

$$
C_{98} = \liminf_{n\to\infty} \frac{F(n)}{n} \ge \frac{642299303638170902274111773739}{409600000000000000000000000000} = 1.5681135342728781\ldots > 1.5681135342728
$$

- **Previous live record (`[Pre2026d]`):** `> 1.5681120125276` (limiting rescaling bound `1.5681120125276185...`)
- **Strict gain over `[Pre2026d]`:** `+0.000001521745278` (`+1.5217e-6`, over `102x` the gain of `[Pre2026d]` over `[NW2026-98aB]`)
- **Unrescaled patch mass $M$:** `19268978927504363 / 12288000000000000 = 1.5681135194909149...` (strictly beating `[NW2026-98aB]` `1.5681119977...` by `+1.5217e-6`)
- **Global rescaling factor $s$:** `100000000942659 / 10^14 = 1.00000000942659`

## Construction Summary

This certificate retains Kawane's pinned $96\times 96$ symmetric height table and clock (`v96_c98a_record.dat`, SHA-256 `f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c`), base scale $\lambda = 100000073/10^8$, and the inherited 6-level Alswek123 and 5-level Kawane exterior angular maxima (maximum $K = 8422049967282687/(2560\cdot 10^{12})$), then improves the final patch in three ways:

1. **Multi-cell final patch:** Scanning the full $96\times 96$ grid shows that the full-chord angular integral of the base table dips below $1$ not only in cell $(90,90)$, but also in cells $(91,91)$, $(90,91)$, and $(91,90)$. Our patch places $107$ symmetric subcell groups ($194$ disjoint subcells at $G=32$, side $1/3072$) across these four cells, visiting $(91,91)$ and $(90,91)/(91,90)$ groups before $(90,90)$ groups.
2. **Exact subtraction of later patch base mass:** When verifying group $k$, all sites in later groups $j > k$ are visited strictly after group $k$. Their base mass $\lambda\rho_{Q_j}$ is therefore absent from the earlier mass table:
   $$
   T_k = \lambda\rho + \sum_{j=0}^{k} (e_j\cdot 10^{-5})\mathbf{1}_{Q_j} - \sum_{j=k+1}^{106} (\lambda\rho_{Q_j})\mathbf{1}_{Q_j}.
   $$
   Because the $194$ subcells are pairwise disjoint, $T_k$ is identically $0$ on $Q_j$ ($j>k$) and strictly nonnegative everywhere on $[0,1]^2$, so the piecewise-constant convex-majorant angular enclosure of `[Gu2026]` §5 applies verbatim. Because $T_k$ is strictly symmetric under $(x,y)\leftrightarrow(y,x)$, verifying one representative per symmetric pair certifies both subcells identically.
3. **Exact global rescaling (`[Pre2026d]` + `[Pre2026a]` Theorem 2):** Multiplying every site mass (exterior and patch) by $s = 100000000942659/10^{14}$ preserves:
   - Exterior angular bound: $3(s\lambda)^2 K / \pi_{\mathrm{lo}}^2 = 0.999999999999\ldots < 1$ (with Machin's exact rational lower bound $\pi_{\mathrm{lo}} > 3.141592653589793$).
   - Patch angular bound: $s^2 \cdot \max_k r_k = 0.999999664477\ldots < 1$ across all $107$ groups ($489$ adaptive boxes).
   - Line-load bound: $s A = 1.999801270371\ldots < 2$, checked exactly over all primitive directions of height $1\le H\le 4$ globally (`glob = 9599039/4800000`), through the $2\times 2$ patch block `[90,92]x[90,92]` (`near_2x2 = 7781257/4800000`, with conservative patch addition $2 e_{\max}/96$), and via the height $\ge 5$ tail bound (`1.59002516...`).

## Verification

Run the standalone, zero-dependency, zero-float Python 3 stdlib verifier:

```bash
python3 -W error verify_c98a.py
```

Verified output (`21.30s` wall clock on 10 CPU cores, zero floats, zero warnings):

- Exterior bound: `3*(s*lam)^2*K/pi_lo^2 = 0.999999999999 < 1`
- Line loads: `s*A = 1.999801270371 < 2`
- Patch enclosure: `107` symmetric groups (`194` subcells), `489` boxes, `s^2*worst = 0.999999664477 < 1`
- Certified bound: `s*M = 642299303638170902274111773739/409600000000000000000000000000 = 1.5681135342728781...`
- Planted negative controls: **7/7 REJECTED**:
  1. `ctrl_1_over_scale`: over-scaling `s` past the exterior angular limit.
  2. `ctrl_2_line_load`: excessive patch height violating `s*A < 2`.
  3. `ctrl_3_raise_k81`: raising group 81 excess from `40000` to `42000`.
  4. `ctrl_4_bad_order`: reversing group order so the shallowest group is visited last.
  5. `ctrl_5_duplicate_subcell`: duplicating a subcell in the patch.
  6. `ctrl_6_nonpositive_excess`: setting a group excess to `0`.
  7. `ctrl_7_bad_table_hash`: mismatching the pinned table SHA-256 digest.

## Files

- `verify_c98a.py`: standalone zero-float exact rational/integer verifier and negative control suite.
- `patch_c98a.json`: 107 symmetric subcell groups (`G=32`) and integer excesses in units of $10^{-5}$.
- `v96_c98a_record.dat`: pinned $96\times 96$ base table and clock (SHA-256 `f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c`).
- `README.md`: this summary.
