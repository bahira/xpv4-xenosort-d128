# XPv4 D=128 on the XENO-SORT lifting

**SimHash + Gray + radix reordering of 2^20 keys, measured against the XPv4
dual AABB/ball page hierarchy at D = 128**, with a brute-force FP32 oracle.

Each key `x_t in R^128` is projected on 20 Rademacher hyperplanes to a 20-bit
code `c_t`; the Gray code `g_t = c_t ^ (c_t>>1)` is sorted by two stable 10-bit
counting passes, reordering the keys so similar codes are adjacent. The XPv4
hierarchy (page 256, chunk 16) is built on the reordered keys and prunes with

```
UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
```

both provably `>= max_t <Q,K_t>` (Hölder for the box, Cauchy-Schwarz for the
ball). The experiment is controlled: same keys, same query, same bounds, only
the order changes.

## Measured on this machine (i7-7660U, 2 cores, WSL Ubuntu, gcc 13.3)

`DP=5 DC=2`:

```
[original order]  build 542 ms | avg page radius 13.32 | brute arg=123456 max=107.6657 | XPv4 122.3 ms hits=1/1 arg=123456 | chunks 65536/65536 (100.000%) | bounds 0 viol
[XENO-SORT order] build 490 ms | avg page radius 12.98 | brute arg=937919 max=107.6657 | XPv4 133.5 ms hits=1/1 arg=937919 | chunks 65536/65536 (100.000%) | bounds 0 viol
RESULT: PASS
exit 0
```

- **argmax exact** in both orders, **0 bound violations**.
- **Negative result**: XENO-SORT ordering cuts the average page radius only
  13.32 -> 12.98 (2.5%), far too little to prune; 100% of chunks stay open in
  both orders. With 20 hyperplanes, 108 of 128 dimensions are unconstrained, so
  the Euclidean norm tail still dominates the ball bound.

This is the same physical limit documented in `xpv4-d128`: at D = 128 the ball
radius over a page is dominated by `sigma^2 chi^2_128`, and code-based
reordering does not remove it. Explicit page-clustered construction (as in the
other D=128 ports) does, because it makes each page a tight Euclidean cluster.

## Honest limits

- The bounds are exact FP32 real arithmetic (the XPv4 algebra, not the int8
  quantized production kernel).
- `DP`/`DC` are heuristic pruning margins, not a fidelity guarantee.
- One synthetic dataset (i.i.d. Gaussian keys, needle = query). It is not a
  claim about a real embedding index.
- The result is a measured negative for XENO-SORT at D = 128, not a speedup.

## Build and run

Linux or WSL (POSIX):

```bash
gcc -O3 -march=native xp_xenosort_d128.c -o xp_xenosort_d128 -lm
./xp_xenosort_d128              # DP=5 DC=2
DP=1 DC=0.5 ./xp_xenosort_d128
```

or `./run.sh` / `make run`.

## License

MIT.
