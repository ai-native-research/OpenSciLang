# Lennard-Jones 能量的两个界：Lean 4 证明

主要定理见 `LJLean.lean`：

- `LJ.energy_ge`：三维空间中 N 个互异点的能量不低于 −9.115582910 N。
- `LJ.two_point_method_limit`：两点法给出的每原子能量下界不可能高于 −8.941643。
- `LJ.Dirs.ten_directions`：第一条定理使用的球面引理。

## 编译

需要 [elan](https://github.com/leanprover/elan)，Lean 版本由 `lean-toolchain` 指定。

```sh
lake exe cache get
lake build
```

`lake build` 会输出三条定理所用的公理。4 核机器约需 15 分钟，建议内存不少于 15 GB。

## 来源

- 依赖 [Mathlib](https://github.com/leanprover-community/mathlib4) v4.35.0 和 H. Pérez-Sánchez 的 [LJStability](https://github.com/hperez-ucam/lennard-jones-stability-lean)（MIT 许可）。
- `LJLean/Energy.lean` 改写自 LJStability 的 `Stability.lean`，许可文本见 `LICENSE-LJStability.txt`。
- 证书数据来自记录 `lj-neighbor-shell` 和 `20261226-123952-uknownperson-7813`；球面引理的证书由本记录计算。
