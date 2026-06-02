/**
 * @file solver.cpp
 * @brief Solver 基类实现：工厂方法与初始化
 *
 * 实现两个关键功能：
 *   1. createDefault()：根据编译选项选择最优求解器后端
 *   2. initialize()：遍历所有约束，调用 computeParams() 计算并存储约束参数
 *
 * 求解器优先级（从高到低）：
 *   qpOASES > GLPK > Seidel
 *   qpOASES 支持 QP（二次目标）和热启动，适合大多数场景；
 *   GLPK 只支持 LP，但对大规模问题更稳定；
 *   Seidel 是内置实现，无外部依赖，专为 TOPPRA 的 2D LP 结构优化。
 */
#include <toppra/solver.hpp>

#include <toppra/constraint.hpp>
#include <toppra/geometric_path.hpp>

// 编译时条件包含求解器头文件
#ifdef BUILD_WITH_qpOASES
#include <toppra/solver/qpOASES-wrapper.hpp>
#endif
#ifdef BUILD_WITH_GLPK
#include <toppra/solver/glpk-wrapper.hpp>
#endif
#include <toppra/solver/seidel.hpp>

namespace toppra {

/**
 * @brief 工厂方法：按编译选项创建最优默认求解器
 *
 * 在编译时通过预处理宏选择，运行时无判断开销。
 * 如需在运行时切换求解器，使用 PathParametrizationAlgorithm::solver() 方法。
 */
SolverPtr Solver::createDefault() {
#ifdef BUILD_WITH_qpOASES
  return std::make_shared<solver::qpOASESWrapper>();
#elif BUILD_WITH_GLPK
  return std::make_shared<solver::GLPKWrapper>();
#else
  // 内置 Seidel：无外部依赖，总是可用
  return std::make_shared<solver::Seidel>();
#endif
}

/**
 * @brief 初始化求解器：计算并存储所有约束在各网格点处的参数
 *
 * 遍历 constraints 列表，对每个约束调用 computeParams()（多态分发到子类实现）。
 * 结果分类存储到 m_constraintsParams.lin（线性不等式约束）和 m_constraintsParams.box（盒约束）。
 *
 * 调用时机：PathParametrizationAlgorithm::initialize() 中，在网格点确定后调用一次。
 * 此后每次 solveStagewiseOptim() 都直接使用预计算的参数，无需重新计算。
 *
 * @param constraints  约束列表
 * @param path         几何路径（用于计算路径导数）
 * @param times        网格点（路径参数值，大小 N+1）
 */
void Solver::initialize (const LinearConstraintPtrs& constraints, const GeometricPathPtr& path,
    const Vector& times)
{
  m_constraints = constraints;
  m_path = path;
  m_times = times;

  // m_N：阶段数（= 网格点数 - 1），solveStagewiseOptim 对 i=0..N 调用
  m_N = times.size() - 1;
  // m_nV：优化变量个数。TOPPRA 中固定为 2：u（路径加速度）和 x（路径速度平方）
  // 若有辅助变量 v，则 m_nV = 2 + dim(v)，但当前实现中辅助变量在约束层内部处理
  m_nV = 2;
  // m_deltas：相邻网格点间距 Δ_i = s_{i+1} - s_i（用于状态转移方程）
  m_deltas = times.tail(m_N) - times.head(m_N);

  if ((m_deltas.array() <= 0).any())
    throw std::invalid_argument("Invalid times.");

  // ── 遍历约束，分类计算参数 ─────────────────────────────────────────────────
  LinearConstraintParams emptyLinParams;  // 无线性不等式时的占位符
  BoxConstraintParams emptyBoxParams;     // 无盒约束时的占位符

  for (std::size_t c = 0; c < m_constraints.size(); ++c) {
    LinearConstraint* lin = m_constraints[c].get();

    // ── 线性不等式约束 ────────────────────────────────────────────────────────
    // hasLinearInequalities() = (nbConstraints() > 0)，即 k > 0
    // 线性约束参数：a[i], b[i], c[i]（每点一组），F, g（常量或每点一组）
    LinearConstraintParams* lparam;
    if (lin->hasLinearInequalities()) {
      m_constraintsParams.lin.emplace_back();  // 添加一个新的参数槽
      lparam = &m_constraintsParams.lin.back();
      lparam->cid = c;  // 记录约束在列表中的索引（便于调试）
    } else
      lparam = &emptyLinParams;  // 无线性不等式，指向空占位符（computeParams 不填写）

    // ── 盒约束 ────────────────────────────────────────────────────────────────
    // hasUbounds()：约束有 u 的上下界
    // hasXbounds()：约束有 x 的上下界（如速度约束）
    BoxConstraintParams* bparam;
    if (lin->hasUbounds() || lin->hasXbounds()) {
      m_constraintsParams.box.emplace_back();
      bparam = &m_constraintsParams.box.back();
      bparam->cid = c;
    } else
      bparam = &emptyBoxParams;

    // ── 调用约束的参数计算（多态分发）────────────────────────────────────────
    // 内部会根据离散化方案（Collocation/Interpolation）调用 computeParams_impl()
    // 并将结果填入 lparam 和 bparam 的各数组
    lin->computeParams(*path, times,
        lparam->a, lparam->b, lparam->c, lparam->F, lparam->g,
        bparam->u, bparam->x);
  }
}

} // namespace toppra
