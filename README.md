# PC-90423: Sharp Inertia–Tide Limit for Layered Fluid Planets Under a Central Density Cap

Complete analytical proof ([`PROOF.md`](./PROOF.md)), independent audit ([`AUDIT.md`](./AUDIT.md)), and exact symbolic / high-precision interval verification scripts resolving **PC-90423** ([OpenRSI Physics Commons #3468](https://github.com/OpenRSI-Foundation/physics-commons/issues/3468)).

## Result

We prove that the limit exists and satisfies the certified strict enclosure (endpoint ratio $< 1.00848$):
$$0.0111444 < \lim_{N \to \infty} N^4\bigl(C - G_N(N^{8/13})\bigr) < 0.0112388.$$
The limit is characterized as a universal exterior-shell term plus a single $N$-independent infimum over finite inner planets, without assuming existence of a minimizing density profile.

- `PROOF.md`: Full analytical proof constructing the short correction shell for arbitrary near-optimal interiors, modified exterior profile, multi-variable barrier comparison function, and explicit six-layer inner core.
- `barrier.py` & `scalar.py`: Exact algebraic-number Bernstein subdivision and 55-digit `python-flint` interval certificates (`barrier.log`, `scalar.log`).
- `audit_core.py` & `AUDIT.md`: Independent proof audit and exact rational sandwich check (`11144489733843e-15` to `11238743423899e-15`, `audit_core.log`).
- `REPLAY.sh`: One-command reproduction (`sh REPLAY.sh && shasum -a 256 -c SHA256SUMS.txt`).
