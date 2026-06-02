/**
 * @file constraint.cpp
 * @brief LinearConstraint 基类实现
 *
 * 实现以下功能：
 *   - allocateLinearPart()：为 a, b, c, F, g 分配正确大小的内存
 *   - checkSizes()：验证输出数组尺寸是否正确（调试用）
 *   - collocationToInterpolate()：将配点法约束扩展为插值法约束
 *   - LinearConstraint::allocateParams()：根据离散化方案和约束类型分配参数
 *   - LinearConstraint::computeParams()：核心公共接口，调用子类 impl 并做插值转换
 *
 * 离散化方案说明：
 *   Collocation（配点法）：每个网格点 i 只检查该点的约束，维度为 m
 *   Interpolation（插值法）：每个节点同时检查 i 和 i+1 两端，维度为 2m
 *   插值法更严格，是默认模式；配点法计算量小，适用于精度要求低的场景
 */
#include <toppra/constraint.hpp>
#include <toppra/geometric_path.hpp>

namespace toppra {

// ─── 打印约束信息 ─────────────────────────────────────────────────────────────

std::ostream& LinearConstraint::print(std::ostream& os) const
{
  return os <<
    "    Discretization Scheme: " << m_discretizationType << "\n"
    "    Has " << (hasLinearInequalities() ? "linear inequalities, " : "")
    << (hasUbounds() ? "bounds on u, " : "")
    << (hasXbounds() ? "bounds on x, " : "") << "\n";
}

void LinearConstraint::discretizationType (DiscretizationType type)
{
  m_discretizationType = type;
}

/// \cond INTERNAL

// ─── 内部辅助函数（不导出） ────────────────────────────────────────────────────

/**
 * @brief 为线性约束的参数数组分配内存
 *
 * 根据网格点数 N、约束维度 k 和变量维度 m，以及 constantF 标志，
 * 分配 a, b, c（各 N 个 m 维向量）和 F, g（constantF=true 时各 1 个，否则各 N 个）。
 *
 * @param N          网格点数（注意是 N，不是 N+1，因为最后一个点不生成约束）
 * @param k          不等式约束个数（g 的维度）
 * @param m          辅助变量 v 的维度（= a, b, c 的维度）
 * @param constantF  F 和 g 是否对所有节点相同
 */
void allocateLinearPart(std::size_t N, Eigen::Index k, Eigen::Index m,
    bool constantF, Vectors& a, Vectors& b, Vectors& c, Matrices& F, Vectors& g)
  TOPPRA_NO_EXPORT;

void allocateLinearPart(std::size_t N, Eigen::Index k, Eigen::Index m,
    bool constantF, Vectors& a, Vectors& b, Vectors& c, Matrices& F, Vectors& g)
{
  // a, b, c 每个网格点各一个，维度均为 m
  a.resize(N);
  b.resize(N);
  c.resize(N);
  // F 和 g：constantF=true 时全程共用一组，否则每点各一组
  if (constantF) {
    F.resize(1);
    g.resize(1);
  } else {
    F.resize(N);
    g.resize(N);
  }
  // 初始化各向量/矩阵的尺寸（不初始化内容，由 computeParams_impl 填充）
  for (Vector& x : a) x.resize(m);
  for (Vector& x : b) x.resize(m);
  for (Vector& x : c) x.resize(m);
  for (Matrix& x : F) x.resize(k, m);  // F 形状：k×m
  for (Vector& x : g) x.resize(k);     // g 形状：k×1
}

/**
 * @brief 验证输出数组的尺寸是否符合预期（调试用，Release 模式可跳过）
 */
void checkSizes (std::size_t N, Eigen::Index k, Eigen::Index m,
    bool constantF, Vectors& a, Vectors& b, Vectors& c, Matrices& F, Vectors& g)
  TOPPRA_NO_EXPORT;

void checkSizes (std::size_t N, Eigen::Index k, Eigen::Index m,
    bool constantF, Vectors& a, Vectors& b, Vectors& c, Matrices& F, Vectors& g)
{
  if (a.size() != N) throw std::invalid_argument("Wrong number of a vectors");
  if (b.size() != N) throw std::invalid_argument("Wrong number of b vectors");
  if (c.size() != N) throw std::invalid_argument("Wrong number of c vectors");
  if (constantF && F.size() != 1)   throw std::invalid_argument("Expected only one F matrix");
  if (constantF && g.size() != 1)   throw std::invalid_argument("Expected only one g matrix");
  if (!constantF && g.size() != N)  throw std::invalid_argument("Wrong number of g matrices");

  for (std::size_t i = 0; i < N; ++i) {
    if (a[i].size() != m) throw std::invalid_argument("Wrong a[i] vector size.");
    if (b[i].size() != m) throw std::invalid_argument("Wrong b[i] vector size.");
    if (c[i].size() != m) throw std::invalid_argument("Wrong c[i] vector size.");
    if (constantF) {
      if (i == 0 && (F[0].rows() != k || F[0].cols() != m))
        throw std::invalid_argument("Wrong F[0] matrix dimensions.");
      if (i == 0 && g[0].size() != k)
        throw std::invalid_argument("Wrong g[0] vector size.");
    } else {
      if (F[i].rows() != k || F[i].cols() != m)
        throw std::invalid_argument("Wrong F[i] matrix dimensions.");
      if (g[i].size() != k)
        throw std::invalid_argument("Wrong g[i] vector size.");
    }
  }
}

/**
 * @brief 将配点法（Collocation）约束转换为插值法（Interpolation）约束
 *
 * 配点法：在每个网格点 i 处检查约束，维度为 m
 *   F * (a[i]*u + b[i]*x + c[i]) ≤ g
 *
 * 插值法：同时检查节点 i 和节点 i+1 两端，维度扩展为 2m
 *   [F  0] * ([a[i],  a[i+1]+2Δ*b[i+1]] * u + [b[i], b[i+1]] * x + [c[i], c[i+1]]) ≤ [g, g]
 *   [0  F]
 *
 * 扩展后的 a 系数：
 *   a_intp[i].head(m) = a_col[i]                       （当前节点的 a）
 *   a_intp[i].tail(m) = a_col[i+1] + 2*Δᵢ*b_col[i+1] （下一节点的 a，加入动态修正）
 *
 * 动态修正项 2Δb 的来源：
 *   在节点 i+1 处，x_{i+1} = x_i + 2Δu，因此等效于：
 *   a_{i+1}*u + b_{i+1}*x_{i+1} = a_{i+1}*u + b_{i+1}*(x_i + 2Δu)
 *                                 = (a_{i+1} + 2Δ*b_{i+1})*u + b_{i+1}*x_i
 *
 * @param gridpoints    网格点向量（用于计算 Δᵢ）
 * @param constantF     F 和 g 是否对所有节点相同
 * @param a_col,...     Collocation 模式下的约束参数（输入）
 * @param a_intp,...    Interpolation 模式下的约束参数（输出，已预分配）
 */
void collocationToInterpolate (const Vector& gridpoints,
    bool constantF,
    const Vectors& a_col, const Vectors& b_col, const Vectors& c_col,
    const Matrices& F_col, const Vectors& g_col,
    Vectors& a_intp, Vectors& b_intp, Vectors& c_intp,
    Matrices& F_intp, Vectors& g_intp)
  TOPPRA_NO_EXPORT;

void collocationToInterpolate (const Vector& gridpoints,
    bool constantF,
    const Vectors& a_col, const Vectors& b_col, const Vectors& c_col,
    const Matrices& F_col, const Vectors& g_col,
    Vectors& a_intp, Vectors& b_intp, Vectors& c_intp,
    Matrices& F_intp, Vectors& g_intp)
{
  std::size_t N (gridpoints.size()-1);
  // Δᵢ = s_{i+1} - s_i，大小为 N 的向量
  Vector deltas (gridpoints.tail(N) - gridpoints.head(N));
  Eigen::Index m (a_col[0].size()),  // 原始变量维度
               k (g_col[0].size());  // 约束个数

  // ── 扩展 a：前半部分用当前节点，后半部分用下一节点（加动态修正项）──────────
  // a_intp[:, :m] = a_col[:]           （前 m 维 = 当前节点）
  // a_intp[i, m:] = a_col[i+1] + 2*Δᵢ*b_col[i+1]  （后 m 维 = 下一节点修正后）
  // a_intp[N, m:] = a_col[N]           （最后一点没有"下一点"，复制自身）
  for (std::size_t i = 0; i <= N; ++i) {
    a_intp[i].head(m) = a_col[i];
    if (i < N)
      a_intp[i].tail(m) = a_col[i+1] + 2 * deltas[i] * b_col[i+1];
    else
      a_intp[N].tail(m) = a_col[N];
  }

  // ── 扩展 b：前半部分用当前节点，后半部分用下一节点（无修正项）──────────────
  // b_intp[i, :m] = b_col[i]，b_intp[i, m:] = b_col[i+1]（或 b_col[N] 对最后一点）
  for (std::size_t i = 0; i <= N; ++i) {
    b_intp[i].head(m) = b_col[i];
    b_intp[i].tail(m) = b_col[std::min(i+1, N)];
  }

  // ── 扩展 c：与 b 相同的扩展规则 ────────────────────────────────────────────
  for (std::size_t i = 0; i <= N; ++i) {
    c_intp[i].head(m) = c_col[i];
    c_intp[i].tail(m) = c_col[std::min(i+1, N)];
  }

  // ── 扩展 F 和 g：块对角化 ──────────────────────────────────────────────────
  // F_intp = [[F, 0],    g_intp = [g, g]
  //           [0, F]]
  // 保证前 k 个约束对应节点 i，后 k 个约束对应节点 i+1
  const auto zero (Matrix::Zero (k, m));  // k×m 零矩阵（填充块对角的非对角块）
  if (constantF) {
    // F 和 g 对所有节点相同：只需构建一个扩展后的版本
    g_intp[0] << g_col[0], g_col[0];  // [g; g]

    F_intp[0] << F_col[0], zero,       // [[F, 0],
                 zero, F_col[0];       //  [0, F]]
  } else {
    // F 和 g 逐节点不同：每个节点分别扩展
    for (std::size_t i = 0; i <= N; ++i) {
      g_intp[i].head(k) = g_col[i];
      g_intp[i].tail(k) = g_col[std::min(i+1,N)];
    }
    for (std::size_t i = 0; i <= N; ++i) {
      F_intp[i] << F_col[i], zero,
                   zero, F_col[std::min(i+1,N)];
    }
  }
}

/// \endcond

// ─── LinearConstraint 公共方法 ────────────────────────────────────────────────

void LinearConstraint::allocateParams(std::size_t N,
    Vectors& a, Vectors& b, Vectors& c, Matrices& F, Vectors& g,
    Bounds ubound, Bounds& xbound)
{
  if (hasLinearInequalities()) {
    // 若为插值法，维度翻倍（同时处理节点 i 和 i+1 两端的约束）
    Eigen::Index m (nbVariables()), k (nbConstraints());
    if (m_discretizationType == Interpolation) {
      m *= 2;
      k *= 2;
    }
    allocateLinearPart (N, k, m, constantF(), a, b, c, F, g);
  }
  // 盒约束分配：每个网格点一个 Bound
  if (hasUbounds()) ubound.resize(N);
  if (hasXbounds()) xbound.resize(N);
}

/**
 * @brief 计算约束参数的核心公共接口
 *
 * 根据离散化方案调用子类 impl：
 *   - Collocation：直接调用 computeParams_impl()
 *   - Interpolation：先以 Collocation 模式调用 impl，再做 collocationToInterpolate 转换
 *
 * 外部调用者（Solver::initialize）通过此接口获取约束参数，
 * 无需关心离散化细节。
 */
void LinearConstraint::computeParams(const GeometricPath& path, const Vector& gridpoints,
    Vectors& a, Vectors& b, Vectors& c, Matrices& F, Vectors& g,
    Bounds& ubound, Bounds& xbound)
{
  Eigen::Index N = gridpoints.size();
  assert (N > 0);
  // 分配输出数组（根据离散化方案决定维度）
  allocateParams(gridpoints.size(), a, b, c, F, g, ubound, xbound);

  if (m_discretizationType == Interpolation && hasLinearInequalities()) {
    // 插值模式：先以原始维度（Collocation）计算，再转换为插值维度
    Vectors a_col, b_col, c_col, g_col;
    Matrices F_col;
    // 临时分配 Collocation 尺寸（原始 k 和 m，非翻倍）
    allocateLinearPart (N, m_k, m_m, constantF(), a_col, b_col, c_col, F_col, g_col);
    // 调用子类实现，填入 Collocation 参数
    computeParams_impl(path, gridpoints, a_col, b_col, c_col, F_col, g_col, ubound, xbound);
    // 转换为 Interpolation 参数（维度翻倍，a 加入动态修正）
    collocationToInterpolate(gridpoints, constantF(),
        a_col, b_col, c_col, F_col, g_col,
        a, b, c, F, g);
  } else {
    // Collocation 模式或无线性不等式（纯盒约束）：直接调用子类实现
    computeParams_impl(path, gridpoints, a, b, c, F, g, ubound, xbound);
  }
}

} // namespace toppra
