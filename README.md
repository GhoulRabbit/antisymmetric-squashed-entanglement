# A parity gap and rigidity for the squashed entanglement of antisymmetric states

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0 · 25 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Matrix checks](check.py) · [Version 1.0](https://github.com/GhoulRabbit/antisymmetric-squashed-entanglement/tree/v1.0) · [Paper page](https://ghoulrabbit.github.io/antisymmetric-squashed-entanglement/)

## The odd-dimensional attainability problem

Can an extension of the antisymmetric state attain the lower bound in (6.6) of [Wilde, p. 24](https://hexagonmath.org/pdf/2612.00097v1#page=24) in odd dimension? **No.** For every fixed odd d ≥ 3 even approximation to arbitrary accuracy is impossible. Theorem 1.1 gives I(A;B|E) > 2 ln((d+2)/d) + (3d)⁻¹²⁹⁶ in nats for every state supported on the antisymmetric subspace and every finite conditioning system. The exact odd-dimensional value remains open.

## Squashed entanglement and PPT distillation

When does squashed entanglement equal PPT-distillable entanglement for the antisymmetric Werner state? **Exactly when d is even.** The PPT value is log₂((d+2)/d) by [Rains, Corollary 5.6](https://arxiv.org/abs/quant-ph/0008047). For odd d our strict gap and the upper bound of [Christandl, Schuch and Winter, Lemma 6](https://arxiv.org/abs/0910.4151) apply also to the Werner–Holevo channel via Wilde’s Corollary 6.3.

## All optimal extensions in even dimension

Is the standard antisymmetric extension unique? Theorem 1.2 classifies every extension with zero deficit, up to an isometry of the memory and an independent auxiliary state. For m = d/2 + 1 the model is the normalized m-particle antisymmetric projection. The trace norm distance to this form is at most a dimension-dependent constant times the deficit to the power 1/576, uniformly in the memory dimension.

## 反对称态的压缩纠缠与最优扩张

奇数维反对称态的压缩纠缠能达到 Wilde 式 (6.6) 的下界吗？任意固定奇数维中，即使允许辅助系统维数任意增大，仍有严格正间隙。压缩纠缠何时等于 PPT 可蒸馏纠缠？当且仅当局部维数为偶数。此时近最优扩张在辅助系统上作等距嵌入后，都接近标准反对称扩张与独立辅助态的张量积。

## Finite matrix checks

Run `python check.py` with Python 3 and NumPy and compare with [the recorded output](checks.txt). The program tests the three remainders in the filter inequality and the exterior model, Lie brackets and marginal map in small dimensions. The proofs of the uniform estimates are in the paper.

## Citation

```bibtex
@misc{Nie2026Antisymmetric,
  author = {Zirun Nie},
  title = {A parity gap and rigidity for the squashed entanglement
           of antisymmetric states},
  year = {2026},
  note = {Preprint, version 1.0, 25 December 2026},
  url = {https://github.com/GhoulRabbit/antisymmetric-squashed-entanglement/tree/v1.0}
}
```
