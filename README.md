# Fisher information need not be convex along the heat flow

**Dimension bounds and exact interpolation of entropy power**

[Read the original PDF](https://github.com/FulgaudAlaix/Dimension-Thresholds-for-Fisher-Information-Convexity-Along-the-Heat-Flow/blob/09acfdc61177b7a99b27442f88f92fc53c1e427e/Heat-Flow.pdf) · [First PDF commit 09acfdc](https://github.com/FulgaudAlaix/Dimension-Thresholds-for-Fisher-Information-Convexity-Along-the-Heat-Flow/commit/09acfdc61177b7a99b27442f88f92fc53c1e427e) · 2026-12-12 17:42:48 UTC

**Paper I of III** · Manuscript dated 2026-12-12. AI-generated research draft for independent review. The manuscript has not been peer reviewed and makes no priority claim.

Which values and derivatives can an entropy-power curve attain at several noise levels? Theorem B gives a complete answer for finite data at fixed scalar covariance when the dimension can grow. The paper also gives two proofs that Fisher information can fail to be convex in the noise variance.

For a random vector X and independent standard Gaussian Z, let I(t) denote the Fisher information of X + √t Z. We study ordinary convexity in the noise variance t > 0. The symbol d∗ denotes the smallest dimension in which some input has I″(t) < 0 at some positive time.

## Results and methods

Here h is Shannon differential entropy and N(t) = exp(2h(t)/d)/(2πe) is entropy power.

1. **Exact interpolation at several times · Theorem B**  
   For centered inputs with covariance P times the identity, the paper characterizes all attainable values and derivatives of entropy power at finitely many positive times when the dimension may grow. Once the conditions on the values, slopes and second derivatives hold, orders 3 through any fixed finite order can be prescribed freely and simultaneously. Finite mixtures of nonsingular Gaussians realize the data exactly in every sufficiently large integer dimension. The Gaussian case gives N(t) = t + P.

2. **Closure of entropy-power curves · §§8–9**  
   Every concave F satisfying t ≤ F(t) ≤ t + P on the positive half-line is a locally uniform limit of entropy-power curves. A Gaussian tree approximates concave polygons. Pairwise independent signs, cyclic shifts and rescaling restore the exact covariance.

3. **From approximation to equality · §§7 and 10**  
   Time smoothing, independent products, an inverse function argument and a correction for integer dimensions turn approximation into exact interpolation. For P = 3 at time 1, fixing (N, N′, N″) = (3, 2, −1) still allows any N‴. Choosing −4 gives I″(1)/d = −2/27.

4. **A four-point proof by random coding · §2**  
   In dimension 4096 a finite Gaussian codebook makes the third finite difference of differential entropy negative at noise variances 1/2, 3/4, 1 and 5/4. This forces I″(t) = 2h‴(t) < 0 somewhere between the endpoints without differentiating a limiting curve.

5. **A rational certificate in dimension 41 · §§3–4 and Appendix**  
   A four-piece quintic Hermite profile raised to the sixth power cancels denominators. Two rational integrations give the same normalized value between −1812 and −1811. Smoothing, periodic repetition and a Gaussian envelope yield probability densities. The profile and calculation are specific to this draft.

6. **Convexity in low dimensions · Theorem A**  
   Weighted integration by parts and three matrix tests give I I″ ≥ c_d (I′)² with c₃ = 0.712, c₄ = 0.467 and c₅ = 0.145. These estimates certify convexity through dimension 5 together with known lower-dimensional results. Paper II improves all three constants.

7. **Instability near Gaussian inputs · §4**  
   In each dimension d ≥ 41 there are inputs approaching the standard Gaussian in total variation, fixed absolute moments and relative Fisher information. At suitable positive times tending to zero, I tends to d, I′ to −d and I″ to −∞. Thus I I″/(I′)² is unbounded below even along this sequence.

8. **Alternating signs of entropy derivatives · Literature and scope**  
   For each fixed smooth counterexample in the indicated construction, the expected alternating sign of differential entropy fails at every order from three onward. Each order can fail at a different time. This statement concerns h, whereas Theorem B concerns entropy power N.

### Precise scope

Let 0 < t₁ < ⋯ < tₘ, k ≥ 2 and P > 0. Write yᵢ = N(tᵢ), sᵢ = N′(tᵢ), cᵢ = N″(tᵢ). For a non-Gaussian input, Theorem B requires sₘ > 1, y₁ > t₁s₁, yₘ < tₘ + P and cᵢ < 0 at every node. Each consecutive secant slope must lie strictly between the two endpoint slopes. These conditions are sufficient as well. The dimension may depend on the entire list of data.

The interval in this paper is 6 ≤ d∗ ≤ 41. The companion drafts narrow it to 10 ≤ d∗ ≤ 22 if their arguments hold. The dimension-41 result has a separate precedent in [Kenta Kitamura’s Lean project](https://github.com/KitaKen1/fisher-information-nonconvexity). The general implication from negative curvature to an unbounded negative ratio appears in [Zou, Fan, Gao and Wang, Theorem 16(b)](https://arxiv.org/html/2605.18081v3).

## Reproduction

The original upload includes [verify_heat41.py](verify_heat41.py) and [verify_heat5.py](verify_heat5.py). Run them in the same directory with Python 3.9 or later. They check rational integrals and matrix minors. The coding, limiting and interpolation arguments require mathematical review.

```sh
python3 verify_heat41.py
python3 verify_heat5.py
```

## 中文导读

**热流下费舍尔信息的凸性与熵功率的插值**

本稿由 AI 生成，尚待独立审阅，未经同行评审。上方时间为首次包含 PDF 的 Git 提交时间。

1. **多时刻精确插值 · 定理 B**  
   对均值为零、协方差为 P 倍单位矩阵的输入，给出有限多个正时刻熵功率数据可实现的充要条件。函数值、一阶和二阶导数满足条件后，可以同时任意指定三阶至任一预先选定有限阶的导数。在每一个充分大的整数维数中，均可由有限个非退化高斯分布的混合精确实现。高斯情形单独对应 N(t) = t + P。

2. **熵功率曲线的闭包 · 第 8–9 节**  
   正半轴上每条满足 t ≤ F(t) ≤ t + P 的凹函数，都可由熵功率曲线在每个紧区间上一致逼近。分层高斯随机树逼近凹折线，两两独立的随机符号、循环置换与缩放恢复精确协方差。

3. **从逼近到等式 · 第 7、10 节**  
   通过时间变量平滑、独立乘积、逆函数定理和整数维数的精确分配，从逼近得到等式。以 P = 3 为例，在 t = 1 固定 (N, N′, N″) = (3, 2, −1) 后，N‴ 仍可任意指定。取 −4 即得 I″(1)/d = −2/27。

4. **四点随机编码证明 · 第 2 节**  
   在 4096 维用随机编码证明存在一个有限码本，使微分熵在噪声方差 1/2、3/4、1、5/4 处的三阶差分为负。由此得到区间内某处 I″(t) = 2h‴(t) < 0，避开对极限曲线求导。

5. **41 维有理数证书 · 第 3–4 节及附录**  
   四段五次 Hermite 插值函数取六次方后消去分母，两种有理数积分算法给出相同的归一化结果，严格介于 −1812 与 −1811 之间。再经光滑化、周期复制和高斯包络得到概率密度。本稿的贡献在于具体剖面和计算，41 维已有先例。

6. **低维定量凸性 · 定理 A**  
   加权分部积分和三个矩阵检验给出 I I″ ≥ c_d (I′)²，三、四、五维常数依次为 0.712、0.467、0.145。结合已知低维结果，得到一至五维的凸性。第二篇提高了这三个常数。

7. **高斯附近的不稳定性 · 第 4 节**  
   在每个 d ≥ 41 的维数，都有输入列在全变差、各个固定阶绝对矩及相对费舍尔信息意义下趋近标准高斯。适当选取趋零的正时刻，I 趋于 d，I′ 趋于 −d，I″ 趋于 −∞。因而沿这列分布，I I″/(I′)² 也无下界。

8. **微分熵高阶交替符号 · 文献与范围说明**  
   对构造中的同一个光滑反例，微分熵从三阶起每一阶预期的交替符号都会在某处失效。各阶失效时刻可不同。这一推论涉及微分熵 h，定理 B 涉及熵功率 N。

取 0 < t₁ < ⋯ < tₘ、k ≥ 2 和 P > 0。令 yᵢ、sᵢ、cᵢ 分别表示 N 在 tᵢ 的值、斜率和二阶导数。非高斯情形的充要条件为 sₘ > 1、y₁ > t₁s₁、yₘ < tₘ + P、所有 cᵢ < 0，且相邻节点间的割线斜率严格介于两端斜率之间，左高右低。所需维数可依赖整组数据。

三篇合读，一般情形的首个失效维数暂定范围为 10 ≤ d∗ ≤ 22。十至二十一维仍待判定。

## Companion papers

- [Paper II · Dimension thresholds for Fisher information along heat flow](https://github.com/FulgaudAlaix/Exact-Finite-Order-Interpolation-of-Entropy-Power-Along-Gaussian-Heat-Flow/blob/6465e17f9d66ada4501f4b09a9dbfecce13a5e31/Heat-Thresholds.pdf)
- [Paper III · Overlapping Poisson profiles and failure of Fisher convexity in dimension 22](https://github.com/FulgaudAlaix/Overlapping-Poisson-profiles-and-failure-of-Fisher-convexity-in-dimension-22/blob/788b9e10c2325d0ee16243fe89b9b08c5bf615b5/Poisson22.pdf)

The links above point to the files in their first PDF commits. These dates document version history. They do not establish independent priority or the exact time of first public access.
