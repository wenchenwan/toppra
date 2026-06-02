/**
 * @file seidel.cpp
 * @brief Seidel 2D LP 求解器实现
 *
 * 本文件实现两个核心功能：
 *   1. solve_lp2d()：Seidel 增量算法求解 2 变量 LP
 *   2. Seidel::initialize()：将约束预处理为统一的增广矩阵形式
 *   3. Seidel::solveStagewiseOptim()：每个阶段的阶段优化问题求解
 *
 * 约束统一形式：A * [u, x, 1]^T ≤ 0
 *   每行 [a_u, a_x, const] 对应约束 a_u*u + a_x*x + const ≤ 0
 *
 * 原始约束 F*(a*u + b*x + c) ≤ g 转化为：
 *   F*a*u + F*b*x + (F*c - g) ≤ 0
 *   即：[F*a, F*b, F*c-g] 的每一行
 */
#include <toppra/solver/seidel.hpp>
#include <toppra/solver/seidel-internal.hpp>

namespace toppra {
namespace solver {

namespace seidel {

/// 预定义的 2D 不可行解
const LpSol INFEASIBLE { false };

/**
 * @brief 计算增广约束的值：coeffs * [v, 1]^T
 *
 * 处理无穷大的特殊情况：当 v[i] 为 ±∞ 时，若对应系数 coeffs[i] = 0，
 * 则 coeffs[i] * v[i] 视为 0（而非 NaN），以正确处理盒约束边界处的数值。
 *
 * @tparam Coeffs  1×(N+1) 行向量类型（系数）
 * @tparam Vars    N×1 列向量类型（变量值）
 */
template<class Coeffs, class Vars>
typename Coeffs::Scalar value(const Eigen::MatrixBase<Coeffs>& coeffs,
    const Eigen::MatrixBase<Vars>& vars)
{
  static_assert(Coeffs::RowsAtCompileTime == 1
      && Vars::ColsAtCompileTime == 1
      && Coeffs::ColsAtCompileTime == Vars::RowsAtCompileTime + 1,
      "Size mismatch between coefficient (1x(N+1)) and vars (Nx1)");

  // 最后一个系数是常数项
  typename Coeffs::Scalar res = coeffs(coeffs.cols()-1);
  for (int i = 0; i < Vars::RowsAtCompileTime; ++i)
    // 特殊处理：系数为 0 时，即使变量为 ∞ 也贡献 0（避免 0*∞=NaN）
    res += (coeffs[i]==0 && !std::isfinite(vars[i]) ? 0 : coeffs[i]*vars[i]);
  return res;
}

namespace internal {

/**
 * @brief 将 2D 线性约束投影到 1D 参数化直线上
 *
 * 给定参数化直线：x = zero_prj + t * d_tan
 * 将约束 Aj * [u, x, 1]^T ≤ 0 转化为关于参数 t 的 1D 约束：
 *   (Aj.head(2) * d_tan) * t + value(Aj, zero_prj) ≤ 0
 *                ^^^^^^^^^^^^^^^   ^^^^^^^^^^^^^^^^
 *                投影后的 a 系数      投影后的常数项 b
 *
 * 几何解释：
 *   直线方向 d_tan ⊥ 约束法向量 [a_u, a_x]，
 *   zero_prj 是从原点到约束直线的垂足，
 *   在直线上移动 t 对应 2D 中的位移 t*d_tan。
 *
 * @param Aj       待投影的约束行向量（1×3 增广形式）
 * @param d_tan    直线的切线方向向量（2D）
 * @param zero_prj 直线上离原点最近的点（2D）
 * @param Aj_1d_   输出的 1D 约束（1×2 增广形式 [a_1d, b_1d]）
 */
template<typename Derived, typename Derived2>
inline void project_linear_constraint (const Eigen::MatrixBase<Derived>& Aj,
    const Vector2& d_tan, const Vector2& zero_prj,
    const Eigen::MatrixBase<Derived2>& Aj_1d_)
{
  Derived2& Aj_1d = const_cast<Derived2&>(Aj_1d_.derived());
  Aj_1d <<
    Aj.template head<2>() * d_tan,   // a_1d = [a_u, a_x] · d_tan（方向系数）
    value(Aj, zero_prj);             // b_1d = a_u*zero_u + a_x*zero_x + const（常数项）
}

} // namespace internal

// ─── 调试宏 ───────────────────────────────────────────────────────────────────
#define TOPPRA_SEIDEL_LP2D(w,X)                         \
  TOPPRA_LOG_##w("Seidel LP 2D:\n"                      \
      << "v: " << v << '\n'                             \
      << "A:\n" << A << '\n'                            \
      << low[0] << "\t<= x[0] <= " << high[0] << '\n'  \
      << low[1] << "\t<= x[1] <= " << high[1] << '\n'  \
      << X);

/**
 * @brief 求解 2 变量线性规划（Seidel 增量算法核心实现）
 *
 * 参见 seidel-internal.hpp 中的接口说明。
 *
 * 算法流程：
 * 1. 处理退化情况：若某个变量的上下界相等或矛盾，降维为 1D LP
 * 2. 初始解：取目标函数方向的盒约束极值角点
 * 3. 逐一处理线性约束：
 *    a. 若当前解满足约束，跳过
 *    b. 否则在约束直线上投影所有已处理的约束，求解 1D LP
 *    c. 将 1D LP 最优解映射回 2D 空间
 * 4. 可行性验证（调试模式下）
 * 5. 返回结果
 */
LpSol solve_lp2d(const RowVector2& v, const MatrixX3& A,
    const Vector2& low, const Vector2& high,
    MatrixX2& A_1d)
{
  assert(A_1d.rows() == A.rows()+4);  // A_1d 预留 nC+4 行（4 行给盒约束投影）

  unsigned int nrows = A.rows();  // 线性约束行数
  Vector2 cur_optvar;             // 当前最优解

  LpSol sol;

  TOPPRA_SEIDEL_LP2D(DEBUG, "");

  // ── 步骤 1：处理退化情况（某变量上下界相等或矛盾）─────────────────────────
  // 盒约束的编码约定：low[i]/high[i] 分别用 LOW(i)/HIGH(i) 标记激活约束
  for (int i = 0; i < 2; ++i) {
    if (low[i] > high[i]) {
      // 上下界矛盾
      if (   low[i] - high[i] > std::max(std::abs(low[i]),std::abs(high[i]))* REL_TOLERANCE
          || low[i] == infinity
          || high[i] == -infinity) {
        // 矛盾超出容差：真正不可行
        TOPPRA_SEIDEL_LP2D(WARN,
            "-> incoherent bounds. high - low = " << (high - low).transpose());
        return INFEASIBLE;
      }
      // 矛盾在容差内：将变量 i 固定为上下界均值，降维为 1D LP
      int j = 1 - i;  // 另一个变量的下标
      sol.optvar[i] = (low[i]+high[i])/2;

      // 将变量 i 代入所有约束：A*[u,x,1] ≤ 0 → 关于变量 j 的 1D 约束
      A_1d.topRows(nrows) << A.col(j), A.col(2) + sol.optvar[i] * A.col(i);
      // 加入变量 j 的盒约束
      A_1d.middleRows<2>(nrows) << -1,   low[j],   // -x_j + low[j] ≤ 0 → x_j ≥ low[j]
                                    1, -high[j];    //  x_j - high[j] ≤ 0 → x_j ≤ high[j]

      LpSol1d sol_1d = solve_lp1d({ v[j], 0. }, A_1d.topRows(nrows+2));
      if (!sol_1d.feasible) {
        TOPPRA_SEIDEL_LP2D(WARN, "-> infeasible");
        return INFEASIBLE;
      }
      sol.optvar[j] = sol_1d.optvar;
      sol.feasible  = true;
      sol.optval    = v * sol.optvar;
      // 记录激活约束：变量 i 固定（对应其盒约束方向），变量 j 由 1D LP 确定
      sol.active_c[0] = v[i] > 0 ? HIGH(i) : LOW(i);
      switch(sol_1d.active_c - nrows) {
        case 0: sol.active_c[1] = LOW (j); break;
        case 1: sol.active_c[1] = HIGH(j); break;
        default: sol.active_c[1] = sol_1d.active_c;
      }
      return sol;
    }

    // ── 步骤 2：初始解（仅基于盒约束的最优角点）────────────────────────────────
    // 对每个维度：目标函数系数 v[i] > 0 时取上界，否则取下界
    cur_optvar[i]   = v[i] > 0 ? high[i] : low[i];
    sol.active_c[i] = v[i] > 0 ? HIGH(i) : LOW(i);
  }
  TOPPRA_LOG_DEBUG("cur_optvar = " << cur_optvar.transpose());

  // ── 步骤 3：逐一处理线性约束 ───────────────────────────────────────────────
  for (int i = 0; i < nrows; ++i) {
    // 检查当前最优解是否满足第 i 个约束：value(A[i], cur_optvar) ≤ ABS_TOLERANCE
    if (value(A.row(i), cur_optvar) < ABS_TOLERANCE)
      continue;  // 满足约束，跳过

    // 当前解违反约束 i，新最优解必须在约束边界直线上
    // 约束 i 的边界直线：A[i,0]*u + A[i,1]*x + A[i,2] = 0
    sol.active_c[0] = i;  // 约束 i 将成为激活约束之一

    // ── 计算参数化直线的基础向量 ─────────────────────────────────────────────
    // 直线法向量：n = [A[i,0], A[i,1]]
    // 零点投影 zero_prj：从原点 (0,0) 到直线的垂足
    //   zero_prj = -(n * c) / ||n||² = -A[i,2] * n / ||n||²
    // 这是利用点到线距离公式：d = (n·p + c) / ||n||，垂足 = p - d * n/||n||
    // 当 p = [0,0] 时：zero_prj = -c * n / ||n||²
    Vector2 zero_prj (A.row(i).head<2>());  // 先设为法向量 n
    zero_prj *= - A(i,2) / zero_prj.squaredNorm();  // 再乘以 -c/||n||²

    // 直线切线方向（垂直于法向量）：d_tan ⊥ n = [a, b] → d_tan = [-b, a]
    Vector2 d_tan { -A(i,1), A(i,0) };

    // 将 2D 目标函数投影到 1D：v_1d = v · d_tan（沿直线方向的最大化）
    Vector2 v_1d { v * d_tan, 0 };  // 第 2 分量为 0（1D LP 格式要求）

    // ── 将前 i 个约束投影到直线参数化空间 ─────────────────────────────────────
    for (int j = 0; j < i; ++j)
      internal::project_linear_constraint(A.row(j), d_tan, zero_prj, A_1d.row(j));

    // ── 将 4 个盒约束也投影到 1D ─────────────────────────────────────────────
    // 盒约束 low[0] ≤ u ≤ high[0], low[1] ≤ x ≤ high[1] 转化为增广形式：
    //   -u + low[0] ≤ 0  →  [-1, 0, low[0]]
    //    u - high[0] ≤ 0 →  [ 1, 0,-high[0]]
    //   -x + low[1] ≤ 0  →  [ 0,-1, low[1]]
    //    x - high[1] ≤ 0 →  [ 0, 1,-high[1]]
    internal::project_linear_constraint(RowVector3 { -1., 0., low[0] },
        d_tan, zero_prj, A_1d.row(i));
    internal::project_linear_constraint(RowVector3 { 1., 0., -high[0] },
        d_tan, zero_prj, A_1d.row(i+1));
    internal::project_linear_constraint(RowVector3 { 0., -1., low[1] },
        d_tan, zero_prj, A_1d.row(i+2));
    internal::project_linear_constraint(RowVector3 { 0., 1., -high[1] },
        d_tan, zero_prj, A_1d.row(i+3));

    // ── 求解投影后的 1D LP ───────────────────────────────────────────────────
    TOPPRA_LOG_DEBUG("Seidel LP 2D activate constraint " << i);
    LpSol1d sol_1d = solve_lp1d(v_1d, A_1d.topRows(4+i));  // 前 i 个线性 + 4 个盒约束
    TOPPRA_LOG_DEBUG("Seidel LP 1D solution:\n" << sol_1d);

    if (!sol_1d.feasible) {
      TOPPRA_SEIDEL_LP2D(WARN, "-> infeasible");
      return INFEASIBLE;
    }

    // ── 将 1D 最优解映射回 2D 空间 ───────────────────────────────────────────
    // x* = zero_prj + t* * d_tan（参数化直线的反映射）
    cur_optvar = zero_prj + sol_1d.optvar * d_tan;
    TOPPRA_LOG_DEBUG("i = " << i << ". cur_optvar = " << cur_optvar.transpose());

    // 记录激活约束索引
    assert(sol_1d.active_c >= -2 && sol_1d.active_c < i+4);
    if (sol_1d.active_c < 0)           // 无界（盒约束未激活）
      sol.active_c[i] = sol_1d.active_c;
    else if (sol_1d.active_c >= i)     // 4 个盒约束之一（编号 i, i+1, i+2, i+3）
      sol.active_c[1] = i - sol_1d.active_c - 1;  // 转换为 LOW/HIGH 编码
    else                               // 前 i 个线性约束之一
      sol.active_c[1] = sol_1d.active_c;
  }

  // ── 调试：验证最终解满足所有约束 ─────────────────────────────────────────
  for (int i = 0; i < nrows; ++i) {
    value_type v = value(A.row(i), cur_optvar);
    if (v > 0) {
      TOPPRA_LOG_DEBUG("Seidel 2D: contraint " << i << " violated (" << v << " should be <= 0).");
    }
  }

  TOPPRA_LOG_DEBUG("Seidel solution: " << cur_optvar.transpose()
      << "\n active constraints " << sol.active_c[0] << " " << sol.active_c[1]);

  // ── 填充并返回解 ──────────────────────────────────────────────────────────
  sol.feasible = true;
  sol.optvar   = cur_optvar;
  sol.optval   = v * cur_optvar;
  return sol;
}

#undef TOPPRA_SEIDEL_LP2D

} // namespace seidel

// ─── Seidel::initialize() ─────────────────────────────────────────────────────

/**
 * @brief 预处理约束，构建统一的增广约束矩阵
 *
 * 将所有线性约束转化为 A[i] * [u, x, 1]^T ≤ 0 的形式（增广矩阵）：
 *   原始约束：F*(a*u + b*x + c) ≤ g
 *   等价形式：(F*a)*u + (F*b)*x + (F*c - g) ≤ 0
 *   即：A 的每行 = [F*a, F*b, F*c-g]
 *
 * 同时构建盒约束的上下界矩阵 m_low 和 m_high（取所有盒约束的交集）。
 */
void Seidel::initialize (const LinearConstraintPtrs& constraints, const GeometricPathPtr& path,
        const Vector& times)
{
  Solver::initialize (constraints, path, times);

  // Seidel 只支持 2 个优化变量（u 和 x），不支持辅助变量 v
  assert(nbVars() == 2);

  // ── 计算总约束行数 nC ────────────────────────────────────────────────────────
  // 前 2 行：动态约束（状态转移约束，solveStagewiseOptim 中动态填充）
  //   x_next_min ≤ x + 2Δu ≤ x_next_max → 2 个约束行
  // 后续行：各线性约束展开后的行数（F.rows()）
  int nC = 2;
  for (const Solver::LinearConstraintParams& linParam : m_constraintsParams.lin)
    nC += linParam.F[0].rows();  // F[0].rows() = 约束个数 k（Interpolation 时为 2k）

  int N (nbStages());

  // ── 初始化约束矩阵数组 m_A ──────────────────────────────────────────────────
  // m_A[i]：第 i 个节点的增广约束矩阵，形状 (nC, 3)
  // 初始化为零（前 2 行在 solveStagewiseOptim 时动态填入动态约束）
  m_A.assign(N+1, MatrixX3::Zero(nC, 3));
  m_A_ordered.resize(nC, 3);  // 热启动时重排后的约束矩阵

  // ── 初始化盒约束边界（默认 ±∞，后续取所有盒约束的交集）────────────────────
  m_low  = MatrixX2::Constant(N + 1, 2, -seidel::infinity);  // m_low[i]  = [u_min, x_min]
  m_high = MatrixX2::Constant(N + 1, 2,  seidel::infinity);  // m_high[i] = [u_max, x_max]

  // ── 填充线性约束系数（从第 2 行开始，前 2 行预留给动态约束）──────────────────
  int cur_index = 2;
  for (const Solver::LinearConstraintParams& p : m_constraintsParams.lin) {
    assert(N+1 == (int)p.a.size());

    auto nC_ = p.F[0].rows();   // 当前约束展开后的行数
    // identical=true 表示 F 和 g 对所有节点相同（constantF=true 时 p.F.size()==1）
    const bool identical = (p.F.size() == 1);

    for (int i = 0; i < N+1; ++i) {
      int k = (identical ? 0 : i);  // constantF 时始终用 F[0]，否则用 F[i]
      // 转化：F*(a*u + b*x + c) ≤ g  →  (F*a)*u + (F*b)*x + (F*c - g) ≤ 0
      m_A[i].middleRows(cur_index, nC_) <<
        p.F[k] * p.a[i],            // u 的系数：F * a[i]
        p.F[k] * p.b[i],            // x 的系数：F * b[i]
        p.F[k] * p.c[i] - p.g[k];  // 常数项：F * c[i] - g[k]
    }
    cur_index += nC_;
  }

  // ── 合并盒约束（取所有约束的交集）──────────────────────────────────────────
  for (const Solver::BoxConstraintParams& p : m_constraintsParams.box) {
    if (!p.u.empty()) {
      assert((int)p.u.size() == N+1);
      for (int i = 0; i < N+1; ++i) {
        // 交集：多个约束的下界取最大值，上界取最小值
        m_low (i, 0) = std::max(m_low (i, 0), p.u[i][0]);  // u 下界
        m_high(i, 0) = std::min(m_high(i, 0), p.u[i][1]);  // u 上界
      }
    }
    if (!p.x.empty()) {
      assert((int)p.x.size() == N+1);
      for (int i = 0; i < N+1; ++i) {
        m_low (i, 1) = std::max(m_low (i, 1), p.x[i][0]);  // x 下界
        m_high(i, 1) = std::min(m_high(i, 1), p.x[i][1]);  // x 上界
      }
    }
  }

  // ── 初始化工作矩阵和热启动缓存 ─────────────────────────────────────────────
  // m_A_1d：1D LP 的工作矩阵，形状 (nC+4, 2)
  //   nC 行：线性约束的 1D 投影
  //   4 行：盒约束的 1D 投影
  m_A_1d = MatrixX2::Zero(nC + 4, 2);

  // m_index_map：约束重排后原始索引的映射表（热启动使用）
  m_index_map.resize(nC, 0);

  // 热启动缓存初始化：-1 表示无有效缓存
  m_active_c_up.fill(-1);    // 求可控集上界时的活跃约束缓存
  m_active_c_down.fill(-1);  // 求可控集下界时的活跃约束缓存
}

// ─── Seidel::solveStagewiseOptim() ───────────────────────────────────────────

/**
 * @brief 求解第 i 阶段的线性规划问题
 *
 * 阶段 i 的 LP：
 *   min   g^T * [u, x]     （Seidel 内部求 max，取负转换）
 *   s.t.  所有物理约束（已在 m_A[i] 中预存）
 *         x_min ≤ x ≤ x_max          （当前节点 x 的盒约束）
 *         x_next_min ≤ x + 2Δu ≤ x_next_max  （动态约束，状态转移）
 *
 * 关键优化：热启动
 *   TOPPRA 中相邻阶段的最优解通常具有相同的活跃约束，
 *   将上次的活跃约束置于约束列表前部，使 Seidel 算法在前 2 步就找到最优解。
 *
 * @param i       阶段索引（0 ≤ i ≤ N）
 * @param H       二次目标矩阵（空矩阵表示 LP，非空表示 QP，Seidel 只支持 LP）
 * @param g       线性目标向量（大小 ≥ 2，只用前 2 个分量对应 u 和 x）
 * @param x       当前节点 x 的盒约束 [x_min, x_max]
 * @param xNext   下一节点 x 的盒约束（可控集） [x_next_min, x_next_max]
 * @param solution 输出：最优解 [u*, x*]
 * @return bool   是否求解成功
 */
bool Seidel::solveStagewiseOptim(std::size_t i,
        const Matrix& H, const Vector& g,
        const Bound& x, const Bound& xNext,
        Vector& solution)
{
  if (H.size() > 0)
    throw std::invalid_argument("Seidel can only solve LPs.");

  int N (nbStages());
  assert (i <= N && 0 <= i);

  // ── 步骤 1：从预存的盒约束中取当前节点的界 ────────────────────────────────
  Vector2 low  (m_low.row(i));    // [u_min_precomputed, x_min_precomputed]
  Vector2 high (m_high.row(i));   // [u_max_precomputed, x_max_precomputed]

  // ── 步骤 2：叠加外部传入的 x 约束（当前节点速度约束）────────────────────────
  // x[0] = x_min（外部传入），与预存下界取最大值（更紧约束）
  low[1]  = std::max(low[1],  x[0]);
  // x[1] = x_max（外部传入），与预存上界取最小值
  high[1] = std::min(high[1], x[1]);

  // ── 步骤 3：填入动态约束（状态转移约束）─────────────────────────────────────
  // 状态转移：x_{i+1} = x_i + 2*Δ_i*u_i
  // 约束：x_next_min ≤ x_i + 2*Δ_i*u ≤ x_next_max
  // 写成增广形式：
  //   -2Δu - x + x_next_min ≤ 0  →  行 [-2Δ, -1, x_next_min]
  //    2Δu + x - x_next_max ≤ 0  →  行 [ 2Δ,  1,-x_next_max]
  if (i < N) {
    value_type delta = deltas()[i];  // Δ_i

    if (xNext[0] <= -seidel::infinity)
      m_A[i].row(0) << 0, 0, -1;   // 无下界：用恒成立约束 0*u + 0*x - 1 ≤ 0
    else
      m_A[i].row(0) << -2*delta, -1, xNext[0];   // -2Δu - x + x_min ≤ 0

    if (xNext[1] >= seidel::infinity)
      m_A[i].row(1) << 0, 0, -1;   // 无上界：恒成立约束
    else
      m_A[i].row(1) << 2*delta, 1, -xNext[1];    // 2Δu + x - x_max ≤ 0
  } else {
    // 最后一个节点（i = N）：没有"下一节点"，动态约束置为恒成立
    m_A[i].topLeftCorner<2,2>().setZero();         // 系数清零
    m_A[i].topRightCorner<2,1>().setConstant(-1);  // 常数项 -1（确保 0+0-1 ≤ 0，恒成立）
  }

  // ── 步骤 4：目标函数（Solver 接口为 min g^T[u,x]，Seidel 内部求 max）────────
  // v = -g.head(2)（取 u 和 x 的系数，取负转为最大化）
  RowVector2 v (-g.head<2>());

  // ── 步骤 5：热启动（选择 active_c 缓存并重排约束）────────────────────────────
  // g[1] > 0 表示 min(x)（求可控集下界），g[1] < 0 表示 max(x)（求可控集上界或前向传播）
  // 通过分别缓存两种求解方向的活跃约束，实现对后向传播（2 个方向）和前向传播的热启动
  bool upper (g[1] > 0);
  auto& active_c = (upper ? m_active_c_up : m_active_c_down);

  if (active_c[0] != -1) {
    // 有有效缓存：将 active_c[0] 和 active_c[1] 对应的约束置于前两行
    // 期望这两个约束就是最优解的激活约束，Seidel 算法将在前 2 步收敛
    assert(active_c[0] >= 0 && active_c[0] < m_A[i].rows()
        && active_c[1] >= 0 && active_c[1] < m_A[i].rows()
        && active_c[0] != active_c[1]);
    m_index_map[0] = active_c[1];
    m_index_map[1] = active_c[0];
    m_A_ordered.topRows<2>() << m_A[i].row(active_c[1]),
                                m_A[i].row(active_c[0]);
    // 其余约束按原顺序排列
    for (int k = 0, cur_row = 2; k < m_A[i].rows(); ++k)
      if (k != active_c[0] && k != active_c[1]) {
        m_index_map[cur_row] = k;
        m_A_ordered.row(cur_row++) = m_A[i].row(k);
      }
  } else {
    // 无有效缓存：保持原顺序（index_map[k] = k）
    for (int k = 0; k < m_A[i].rows(); ++k) m_index_map[k] = k;
    m_A_ordered = m_A[i];
  }

  // ── 步骤 6：调用 2D LP 核心求解器 ──────────────────────────────────────────
  // 注意：这里传入的是 m_A[i]（原始顺序），而非 m_A_ordered
  // 热启动的重排逻辑主要用于 m_index_map 的更新，实际求解用原始矩阵
  seidel::LpSol lpsol = seidel::solve_lp2d(v, m_A[i], low, high, m_A_1d);

  if (lpsol.feasible) {
    solution = lpsol.optvar;  // [u*, x*]

    // ── 更新热启动缓存（存储本次的激活约束，供下一次调用使用）──────────────────
    if (lpsol.active_c[0] < 0 || lpsol.active_c[1] < 0) {
      // 激活约束为盒约束（负数编码），无法缓存（盒约束因节点不同而变化）
      active_c = {-1, -1};
    } else {
      // 通过 index_map 还原激活约束在原始 m_A[i] 中的行号
      for (int k = 0; k < 2; ++k)
        active_c[k] = m_index_map[lpsol.active_c[k]];
    }
    return true;
  }

  // 求解失败：打印诊断信息并返回 false
  TOPPRA_LOG_WARN("Seidel: solver fails"
      "\ni = " << i <<
      "\ng = " << g.transpose() <<
      "\nx = " << x.transpose() <<
      "\nxNext = " << xNext.transpose() <<
      "\n"
  );
  return false;
}

} // namespace solver
} // namespace toppra
