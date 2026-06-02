/**
 * @file algorithm.cpp
 * @brief PathParametrizationAlgorithm 基类实现
 *
 * 实现了 TOPPRA 双遍扫描的公共部分：
 *   - computePathParametrization()：主入口，协调初始化→后向→前向
 *   - computeControllableSets()：后向传播，逐节点求解 2 个 LP
 *   - computeFeasibleSets()：可行集计算（仅分析用）
 *   - initialize()：网格点生成 + 求解器初始化
 *   - setGridpoints()：手动设置网格点并验证合法性
 */
#include <toppra/algorithm.hpp>

#include <algorithm>
#include <cstddef>
#include <iostream>
#include "toppra/toppra.hpp"

namespace toppra {

PathParametrizationAlgorithm::PathParametrizationAlgorithm(
    LinearConstraintPtrs constraints, const GeometricPathPtr &path)
    : m_constraints(std::move(constraints)), m_path(path) {};

// ─── 主入口 ───────────────────────────────────────────────────────────────────

ReturnCode PathParametrizationAlgorithm::computePathParametrization(value_type vel_start,
                                                                    value_type vel_end) {
  // 1. 初始化：生成网格点、计算约束参数（幂等，已初始化则跳过）
  initialize();
  // 2. 求解器热启动（qpOASES 等支持热启动的求解器在此初始化内部状态）
  m_solver->setupSolver();

  // 3. 后向传播：终点速度约束为 [vel_end, vel_end]（起止速度相同）
  Bound vel_ends;
  vel_ends.setConstant(vel_end);  // [vel_end, vel_end]，即终点速度精确为 vel_end
  m_data.ret_code = computeControllableSets(vel_ends);
  if ((int)m_data.ret_code > 0) {
    return m_data.ret_code;  // 后向传播失败，提前返回
  }

  // 4. 前向传播（由子类实现）
  m_data.ret_code = computeForwardPass(vel_start);
  return m_data.ret_code;
};

// ─── 后向传播 ─────────────────────────────────────────────────────────────────

ReturnCode PathParametrizationAlgorithm::computeControllableSets(
    const Bound &vel_ends) {
  TOPPRA_LOG_DEBUG("computeControllableSets");
  bool solver_ret;
  Vector g_upper{2}, g_lower{2}, solution;

  // 目标函数说明（Solver 接口为 min g^T [u, x]）：
  //   g_upper = [ε, -1]：min(-x + ε*u) ≈ max(x)，求可控集上界
  //   g_lower = [-ε, 1]：min(x - ε*u) ≈ min(x)，求可控集下界
  // 使用小的 ε=1e-9 而非 0，避免目标函数方向恰好垂直导致的数值问题
  g_upper << 1e-9, -1;
  g_lower << -1e-9, 1;

  // 终点可控集：速度精确为 vel_end，因此可控集退化为点
  // cwiseAbs2() 逐元素平方：[vel_end, vel_end]² = [vel_end², vel_end²]
  m_data.controllable_sets.row(m_N) = vel_ends.cwiseAbs2();

  Matrix H;  // 空矩阵 H（大小 0×0）表示 LP 而非 QP（无二次项）
  // x 的初始盒约束（防止求解器在 x 无界时数值溢出）
  Bound x (m_initXBound), x_next;

  // 从 i=N-1 倒退到 i=0
  // 注意：i 为 size_t（无符号），当 i=0 时执行 i-- 会变成 (size_t)-1（最大值）
  // 因此循环条件 i != (size_t)-1 等价于"i 从 N-1 一直减到 0 后退出"
  for (std::size_t i = m_N - 1; i != (std::size_t)-1; i--) {
    TOPPRA_LOG_DEBUG(i << ", " << m_N);
    // x_next 是下一节点（i+1）的可控集，刚刚在上一次迭代中计算完毕
    x_next = m_data.controllable_sets.row(i + 1);

    // ── 求可控集上界：max x_i ────────────────────────────────────────────────
    // 约束：(u_i, x_i) 满足所有物理约束，且 x_i + 2Δ_i u_i ∈ K_{i+1}
    solver_ret = m_solver->solveStagewiseOptim(i, H, g_upper, x, x_next, solution);

    if (!solver_ret) {
      TOPPRA_LOG_DEBUG("Fail: controllable, upper problem, idx: " << i);
      m_errorStream <<
        "Failed to compute controllable set, upper problem, at idx " << i <<
        "\ng_upper = " << g_upper.transpose() <<
        "\nx = " << x <<
        "\nx_next = " << x_next <<
        '\n';
      return ReturnCode::ERR_FAIL_CONTROLLABLE;
    }
    // solution[1] 是最优解中 x 的值（solution = [u*, x*]）
    m_data.controllable_sets(i, 1) = solution[1];  // 上界

    // ── 求可控集下界：min x_i ────────────────────────────────────────────────
    solver_ret = m_solver->solveStagewiseOptim(i, H, g_lower, x, x_next, solution);

    TOPPRA_LOG_DEBUG("down: " << solution.transpose());
    if (!solver_ret) {
      TOPPRA_LOG_DEBUG("Fail: controllable, lower problem, idx: " << i);
      m_errorStream <<
        "Failed to compute controllable set, lower problem, at idx " << i <<
        "\ng_lower = " << g_lower.transpose() <<
        "\nx = " << x <<
        "\nx_next = " << x_next <<
        '\n';
      return ReturnCode::ERR_FAIL_CONTROLLABLE;
    }
    // 确保下界非负（x = ṡ² ≥ 0 在物理上必须成立）
    // 某些求解器可能因数值误差返回略微负的值，用 max(0, ...) 修正
    m_data.controllable_sets(i, 0) = std::max(0.0, solution[1]);  // 下界
  }
  return ReturnCode::OK;
}

// ─── 可行集计算 ───────────────────────────────────────────────────────────────

ReturnCode PathParametrizationAlgorithm::computeFeasibleSets() {
  initialize();  // 确保已初始化
  bool solver_ret;
  Vector g_upper{2}, g_lower{2}, solution;
  g_upper << 1e-9, -1;   // max x（求上界）
  g_lower << -1e-9, 1;   // min x（求下界）

  Matrix H;
  Bound x, x_next;
  // 可行集计算不考虑"能否到达终点"，因此 x_next 设为宽松的 [0, 100]
  x << 0, 100;
  x_next << 0, 100;

  // 正向遍历所有节点（与后向传播方向相反）
  for (std::size_t i = 0; i < m_N + 1; i++) {
    // 求可行集上界
    solver_ret = m_solver->solveStagewiseOptim(i, H, g_upper, x, x_next, solution);
    if (!solver_ret) {
      TOPPRA_LOG_DEBUG("Fail: feasible, upper problem, idx: " << i);
      m_errorStream <<
        "Failed to compute feasible set, upper problem, at idx " << i <<
        "\ng_upper = " << g_upper.transpose() <<
        "\nx = " << x <<
        "\nx_next = " << x_next <<
        '\n';
      return ReturnCode::ERR_FAIL_FEASIBLE;
    }
    m_data.feasible_sets(i, 1) = solution[1];

    // 求可行集下界
    solver_ret = m_solver->solveStagewiseOptim(i, H, g_lower, x, x_next, solution);
    if (!solver_ret) {
      TOPPRA_LOG_DEBUG("Fail: feasible, lower problem, idx: " << i);
      m_errorStream <<
        "Failed to compute feasible set, lower problem, at idx " << i <<
        "\ng_lower = " << g_lower.transpose() <<
        "\nx = " << x <<
        "\nx_next = " << x_next <<
        '\n';
      return ReturnCode::ERR_FAIL_FEASIBLE;
    }
    m_data.feasible_sets(i, 0) = solution[1];
  }
  return ReturnCode::OK;
}

// ─── 手动设置网格点 ───────────────────────────────────────────────────────────

void PathParametrizationAlgorithm::setGridpoints(const Vector& gridpoints)
{
  Bound I (m_path->pathInterval());
  auto s = gridpoints.size();
  m_N = s - 1;  // 网格点数 N+1，段数 N

  // 验证：首尾网格点必须与路径端点对齐
  if (   std::fabs(gridpoints[0] - I(0)) > TOPPRA_NEARLY_ZERO
      || std::fabs(gridpoints[gridpoints.size()-1] - I(1)) > TOPPRA_NEARLY_ZERO)
    throw std::invalid_argument("Path interval does not match first and last gridpoints.");

  // 验证：网格点必须严格递增（否则 Δ_i ≤ 0，状态转移方程退化）
  if (((gridpoints.tail(s-1) - gridpoints.head(s-1)).array() <= 0).any())
    throw std::invalid_argument("gridpoints should be strictly increasing.");

  m_data.gridpoints = gridpoints;
  m_initialized = false;  // 网格点改变，需要重新初始化求解器
}

// ─── 初始化 ───────────────────────────────────────────────────────────────────

void PathParametrizationAlgorithm::initialize() {
  m_errorStream = std::stringstream();  // 重置错误信息
  if (m_initialized) return;           // 已初始化则跳过（幂等）
  if (!m_solver)
    throw std::logic_error("You must set a solver first.");
  Bound I (m_path->pathInterval());

  // ── 确定网格点 ────────────────────────────────────────────────────────────
  if (m_data.gridpoints.size() == 0) {
    if (m_N == 0) {
      // m_N = 0：自动生成自适应网格（在曲率大的地方加密）
      m_data.gridpoints = m_path->proposeGridpoints();
      m_N = m_data.gridpoints.size() - 1;
    } else {
      // 默认：N+1 个均匀分布的网格点
      m_data.gridpoints = Vector::LinSpaced(m_N + 1, I(0), I(1));
    }
    TOPPRA_LOG_DEBUG("gridpoints used:" << m_data.gridpoints.transpose());
  } else if (m_data.gridpoints.size() != m_N + 1) {
    // 用户已通过 setGridpoints() 设置，但数量与 m_N 不符
    throw std::invalid_argument("number of gridpoints does not match attribute N.");
  }

  // ── 分配结果数组 ─────────────────────────────────────────────────────────
  auto s = m_data.gridpoints.size();
  m_data.parametrization.resize(s);        // 最优路径速度平方 x_i*
  m_data.controllable_sets.resize(s, 2);   // 可控集 (N+1, 2)
  m_data.feasible_sets.resize(s, 2);       // 可行集 (N+1, 2)

  // ── 初始化求解器（计算所有约束在各网格点处的参数）─────────────────────────
  // 此步骤对每个约束调用 computeParams()，计算 a[i], b[i], c[i], F, g 等
  m_solver->initialize(m_constraints, m_path, m_data.gridpoints);
  m_initialized = true;
}

}  // namespace toppra
