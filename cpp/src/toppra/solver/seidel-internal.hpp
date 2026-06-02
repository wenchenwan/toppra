/**
 * @file seidel-internal.hpp
 * @brief Seidel 2D LP 求解器的核心算法：1D 和 2D LP 求解
 *
 * 本文件实现 TOPPRA 中核心的小规模 LP 求解器（Seidel 增量算法）：
 *   - solve_lp1d()：求解 1 变量 LP（模板函数，头文件内实现）
 *   - solve_lp2d()：求解 2 变量 LP（声明在此，实现在 seidel.cpp）
 *
 * 算法选择原因：
 *   TOPPRA 每步只有 2 个优化变量（u 和 x），但约束数量 nC = O(n_joints)。
 *   对于固定维度的 LP，Seidel 算法的期望复杂度为 O(nC)（在约束随机排序时），
 *   远优于通用 LP 求解器的多项式复杂度。
 *
 * 数值容差说明：
 *   TINY = 1e-10：避免除以极小数（分母保护）
 *   REL_TOLERANCE = 1e-10：相对容差，用于判断约束是否本质不可行
 *   ABS_TOLERANCE = 1e-13：绝对容差，用于处理数值零点附近的特殊情况
 */
#ifndef TOPPRA_SOLVER_SEIDEL_INTERNAL_HPP
#define TOPPRA_SOLVER_SEIDEL_INTERNAL_HPP

#include <toppra/solver/seidel.hpp>

namespace toppra {
namespace solver {

// ─── 小维度 Eigen 类型别名（固定大小，编译器可优化为寄存器操作）─────────────────
typedef Eigen::Matrix<value_type, 2, 1>              Vector2;    // 2D 列向量
typedef Eigen::Matrix<value_type, 1, 2>              RowVector2; // 2D 行向量
typedef Eigen::Matrix<value_type, 3, 1>              Vector3;    // 3D 列向量（增广坐标）
typedef Eigen::Matrix<value_type, 1, 3>              RowVector3; // 3D 行向量
typedef Eigen::Matrix<value_type, Eigen::Dynamic, 2> MatrixX2;   // N×2 矩阵
typedef Eigen::Matrix<value_type, Eigen::Dynamic, 3> MatrixX3;   // N×3 矩阵（增广约束）

namespace seidel {

// ─── 可控集上下界的编码约定 ────────────────────────────────────────────────────
// 用负整数编码盒约束的索引，与线性约束的非负整数索引区分
// active_c 数组中：
//   >= 0：线性约束的行号
//   -1 (LOW_0)  ：变量 0（u）的下界约束激活
//   -2 (HIGH_0) ：变量 0（u）的上界约束激活
//   -3 (LOW_1)  ：变量 1（x）的下界约束激活
//   -4 (HIGH_1) ：变量 1（x）的上界约束激活
constexpr int LOW_0  = -1,
              HIGH_0 = -2,
              LOW_1  = -3,
              HIGH_1 = -4;

// 便捷函数：返回变量 i（0 或 1）的下/上界编码
constexpr int LOW (int i) { return (i == 0) ? LOW_0  : LOW_1 ; }
constexpr int HIGH(int i) { return (i == 0) ? HIGH_0 : HIGH_1; }

// ─── LP 解结构体 ──────────────────────────────────────────────────────────────

/// 1D LP 的求解结果
struct LpSol1d {
  bool       feasible;   ///< 是否可行
  value_type optvar;     ///< 最优解 x*
  int        active_c;   ///< 激活约束的索引（-1=下界激活，-2=上界激活，≥0=线性约束）
};

/// 2D LP 的求解结果
struct LpSol {
  bool                  feasible;   ///< 是否可行
  value_type            optval;     ///< 最优目标函数值
  Vector2               optvar;     ///< 最优解 [u*, x*]
  std::array<int, 2>    active_c;   ///< 两个激活约束的索引（2D LP 最优解恰有 2 个激活约束）
};

/// 输出 LpSol1d（调试用）
inline std::ostream& operator<< (std::ostream& os, const LpSol1d& sol)
{
  if (!sol.feasible) return os << "infeasible";
  return os << "feasible. x* = " << sol.optvar
    << ", active_c = " << sol.active_c;
}

/// 输出 LpSol（调试用）
inline std::ostream& operator<< (std::ostream& os, const LpSol& sol)
{
  if (!sol.feasible) return os << "infeasible";
  return os << "feasible: " << sol.optval
    << "\n\toptvar: " << sol.optvar.transpose()
    << "\n\tactive_c: " << sol.active_c[0] << ' ' << sol.active_c[1];
}

/// 预定义的 1D 不可行解（避免重复构造）
constexpr LpSol1d INFEASIBLE_1D { false };

// ─── 数值容差常量 ──────────────────────────────────────────────────────────────
/// 分母保护：避免除以绝对值小于 TINY 的数
constexpr double TINY = 1e-10;
/// 相对容差：约束 ax+b≤0 中，若 b*REL_TOL > |a|，认为约束本质不可行
/// （b 远大于 a 意味着无论 x 取何值，b 项都主导，约束近似为 b ≤ 0，而 b > 0 则不可行）
constexpr double REL_TOLERANCE = 1e-10;
/// 绝对容差：微小的约束违反（< ABS_TOLERANCE）视为数值噪声，忽略
constexpr double ABS_TOLERANCE = 1e-13;

/// 1D 正无穷（用于初始化上下界）
constexpr value_type infinity = std::numeric_limits<value_type>::infinity();

// ─── 调试宏：打印 1D LP 问题的输入 ───────────────────────────────────────────
#define TOPPRA_SEIDEL_LP1D(w,X)                         \
  TOPPRA_LOG_##w("Seidel LP 1D:\n"                      \
      << "max  v * [ x, 1 ]\n"                          \
      << "s.t. A * [ x, 1 ] <= 0\n"                     \
      << "v: " << v << '\n'                             \
      << "A:\n" << A << '\n'                            \
      << X);

/**
 * @brief 求解 1 变量线性规划（Seidel 1D 算法）
 *
 * 问题形式：
 *   max   v[0]*x + v[1]
 *   s.t.  A * [x, 1]^T ≤ 0
 *
 * 等价于：对每行 i，约束 A[i,0]*x + A[i,1] ≤ 0
 *   若 A[i,0] > 0：x ≤ -A[i,1]/A[i,0]（上界约束）
 *   若 A[i,0] < 0：x ≥ -A[i,1]/A[i,0]（下界约束）
 *   若 A[i,0] = 0：约束退化为 A[i,1] ≤ 0（常数约束，直接判断可行性）
 *
 * 算法复杂度：O(n)，其中 n = A.rows()
 *
 * @tparam Derived  Eigen 矩阵类型（用于支持不同形状的矩阵块）
 * @param v    目标函数系数 [v_x, v_const]（最大化 v[0]*x + v[1]）
 * @param A    约束矩阵，形状 (n, 2)，每行 [a_i, b_i] 对应约束 a_i*x + b_i ≤ 0
 * @return LpSol1d  求解结果（可行时包含最优解和激活约束索引）
 */
template<typename Derived>
LpSol1d solve_lp1d(const RowVector2& v, const Eigen::MatrixBase<Derived>& A)
{
  // 初始化：上下界为 ±∞（无约束时的默认范围）
  value_type cur_min = -infinity,   // x 的当前下界
             cur_max =  infinity;   // x 的当前上界
  int active_c_min = -1,            // 达到下界时的激活约束（-1 = 初始下界约束）
      active_c_max = -2;            // 达到上界时的激活约束（-2 = 初始上界约束）

  auto a (A.col(0)), b (A.col(1));  // a[i] 和 b[i] 列的引用（避免重复索引）

  TOPPRA_SEIDEL_LP1D(DEBUG, "");
  bool maximize { v[0] > 0 };  // 是否最大化 x（v[0]>0 时最大化）

  for (int i = 0; i < A.rows(); ++i) {
    // 约束 i：a[i]*x + b[i] ≤ 0
    //
    // 不可行性检测（当 b[i] >> |a[i]| 时）：
    //   若 a[i] > 0：约束等价于 x ≤ -b[i]/a[i] < 0，而若 b[i]/a[i] 极大，则上界为极大负数
    //   若 a[i] < 0：约束等价于 x ≥ -b[i]/a[i] > 0，而若 b[i]/|a[i]| 极大，则下界为极大正数
    //   两种情况都表明约束本质上不可行
    // 判断条件：b[i] * REL_TOLERANCE > |a[i]|（即 b[i] 远大于 |a[i]|）
    if (b[i] * REL_TOLERANCE > std::abs(a[i])) {
      TOPPRA_SEIDEL_LP1D(WARN, "-> constraint " << i << " infeasible.");
      // 特殊情况：a[i] = 0 且 b[i] 很小（接近 0 但略超过 ABS_TOLERANCE）
      // 约束变为 b[i] ≤ 0，若 b[i] < ABS_TOLERANCE 则视为数值噪声，忽略
      if (std::abs(a[i]) == 0.0 && b[i] < ABS_TOLERANCE) {
        TOPPRA_LOG_WARN("but considered feasible because a["<<i<<"]==0 and b["<<i<<"]"<<ABS_TOLERANCE<<".");
        continue;
      }
      return INFEASIBLE_1D;  // 约束明确不可行
    }

    if (a[i] > 0) {
      // a > 0：a*x + b ≤ 0 → x ≤ -b/a（上界约束）
      if (a[i] * cur_max + b[i] > 0) {  // 当前上界不满足此约束，需要收紧
        cur_max = std::min(-b[i]/a[i], cur_max);
        active_c_max = i;  // 记录使上界变紧的约束
      }
    } else if (a[i] < 0 && a[i] * cur_min + b[i] > 0) {
      // a < 0：a*x + b ≤ 0 → x ≥ -b/a（下界约束，除以负数翻转方向）
      cur_min = std::max(-b[i]/a[i], cur_min);
      active_c_min = i;  // 记录使下界变紧的约束
    }
    // a = 0 且 b ≤ 0：约束恒成立，跳过
  }

  // ── 检查可行区间是否有效 ─────────────────────────────────────────────────────
  // 数值容差处理：上下界极接近时（差值 < 2*ABS_TOLERANCE），稍微扩展使区间非空
  if (cur_max < cur_min && cur_min - cur_max < 2 * ABS_TOLERANCE) {
    cur_min -= ABS_TOLERANCE;
    cur_max += ABS_TOLERANCE;
  }

  // 检查不可行情况：上界 < 下界（考虑相对和绝对容差）
  if (   cur_min - cur_max > std::max(std::abs(cur_min),std::abs(cur_max))*REL_TOLERANCE
      || cur_min == infinity    // 下界为 +∞（所有正系数约束都强制 x 为 -∞）
      || cur_max == -infinity) {// 上界为 -∞
    TOPPRA_SEIDEL_LP1D(WARN, "-> incoherent bounds. high - low = "
        << cur_max << " - " << cur_min << " = " << cur_max - cur_min);
    return INFEASIBLE_1D;
  }

  // ── 计算最优解 ────────────────────────────────────────────────────────────────
  if (v[0] == 0) {
    // 目标函数不依赖 x（v[0]=0），返回区间内任意合法点
    value_type x;
    if (cur_min != -infinity)
      if (cur_max != infinity) return { true, (cur_max/2+cur_min/2), active_c_min };
      else                     return { true, cur_min, active_c_min };
    else                       return { true, cur_max, active_c_max };
  }
  if (maximize)
    return LpSol1d{ true, cur_max, active_c_max };  // 最大化：取上界
  else
    return LpSol1d{ true, cur_min, active_c_min };  // 最小化：取下界
}

#undef TOPPRA_SEIDEL_LP1D

/**
 * @brief 求解 2 变量线性规划（Seidel 2D 算法）
 *
 * 问题形式：
 *   max     v^T * [u, x]
 *   s.t.    A * [u, x, 1]^T ≤ 0      （线性约束，增广形式）
 *           low ≤ [u, x] ≤ high       （盒约束）
 *
 * 算法思路（Seidel 增量法）：
 *   1. 初始解：仅考虑盒约束，取目标函数方向上的极值角点
 *   2. 逐一检查线性约束，若当前解违反约束 i，则：
 *      a. 在约束 i 所定义的直线上，将所有前 i 个约束投影到 1D
 *      b. 求解 1D LP，找到直线上的最优点
 *      c. 更新当前最优解
 *   3. 返回最终最优解及激活约束
 *
 * 复杂度：期望 O(nC)（随机排序下），最坏 O(nC²)
 *
 * @param v      目标函数系数（2D 行向量）
 * @param A      约束矩阵，形状 (nC, 3)，每行 [a_u, a_x, const]
 * @param low    变量下界 [u_min, x_min]
 * @param high   变量上界 [u_max, x_max]
 * @param A_1d   预分配的工作矩阵，形状 (nC+4, 2)（避免每次分配）
 * @return LpSol 求解结果
 */
LpSol solve_lp2d(const RowVector2& v, const MatrixX3& A,
    const Vector2& low, const Vector2& high,
    MatrixX2& A_1d);

} // namespace seidel
} // namespace solver
} // namespace toppra

#endif
