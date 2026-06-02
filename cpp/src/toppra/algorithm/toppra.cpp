/**
 * @file toppra.cpp
 * @brief TOPPRA 算法前向传播实现
 *
 * TOPPRA（Time-Optimal Path Parametrization via Reachability Analysis）
 * 的前向传播目标：在每个节点贪心地最大化路径速度，从而最小化总行程时间。
 *
 * 优化问题（第 i 步）：
 *   max  x_{i+1} = x_i + 2*Δ_i*u_i
 *   等价于 max(2Δ_i*u + x)，即目标函数 g = [-2Δ_i, -1]（转为 min）
 *
 * 约束：
 *   - x_i 已知（固定为上一步的结果）
 *   - (u_i, x_i) 满足所有物理约束
 *   - x_{i+1} ∈ K_{i+1}（必须落在可控集内，保证后续可行）
 */
#include <toppra/algorithm/toppra.hpp>

#include <memory>
#include <toppra/algorithm.hpp>
#include <toppra/toppra.hpp>

namespace toppra {
namespace algorithm {

TOPPRA::TOPPRA(LinearConstraintPtrs constraints, const GeometricPathPtr &path)
    : PathParametrizationAlgorithm{std::move(constraints), path} {
  // 构造时创建默认求解器（按编译选项选择 qpOASES/GLPK/Seidel）
  m_solver = Solver::createDefault();
}

ReturnCode TOPPRA::computeForwardPass(value_type vel_start) {
  TOPPRA_LOG_DEBUG("computeForwardPass");
  bool solver_ret;
  Vector g_upper{2}, solution{2};
  Matrix H;   // 空矩阵，表示 LP（无二次项）
  auto deltas = m_solver->deltas();   // Δ_i = s_{i+1} - s_i，预计算的间距数组

  Bound x, x_next;
  // 初始化：起点速度（非平方）直接存储
  // 注意：vel_start 是 ṡ，而 parametrization 存储 x = ṡ²
  m_data.parametrization(0) = vel_start;  // 此处存 ṡ 而非 ṡ²，是因为外部传入的是速度

  for (std::size_t i = 0; i < m_data.parametrization.size() - 1; i++) {
    TOPPRA_LOG_DEBUG("i: " << i);

    // ── 构造目标函数 g = [-2Δ_i, -1] ──────────────────────────────────────
    // 最大化 x_{i+1} = x_i + 2Δ_i u_i
    // 转为 min g^T[u,x]：g = [-2Δ_i, -1]，则 g^T[u,x] = -2Δ_i u - x
    // min(-2Δ_i u - x) ≡ max(2Δ_i u + x) = max(x_{i+1})
    g_upper << -2 * deltas(i), -1;

    // ── 固定当前状态 x_i ───────────────────────────────────────────────────
    // x 的上下界都设为 parametrization[i]，即固定当前速度平方
    x.setConstant(m_data.parametrization(i));

    // ── 设置下一步的可达范围 ───────────────────────────────────────────────
    // x_next 是可控集 K_{i+1}，确保求出的 x_{i+1} 仍能到达终点
    x_next = m_data.controllable_sets.row(i + 1);

    // ── 求解当前阶段的最优控制 u_i ─────────────────────────────────────────
    solver_ret = m_solver->solveStagewiseOptim(i, H, g_upper, x, x_next, solution);
    if (!solver_ret) {
      TOPPRA_LOG_WARN("Fail: forward pass, idx: " << i);
      m_errorStream <<
        "Forward pass failed at idx " << i <<
        "\ng_upper = " << g_upper.transpose() <<
        "\nx = " << x <<
        "\nx_next = " << x_next <<
        '\n';
      return ReturnCode::ERR_FAIL_FORWARD_PASS;
    }

    // ── 由状态转移方程计算下一步速度，并截断到可控集范围 ───────────────────
    // 理论值：x_{i+1} = x_i + 2*Δ_i*u_i*
    // 截断原因：数值误差可能使计算值略微越界，clamp 到 [K_lb, K_ub] 保证后续可行性
    // 不能直接用 solution[1]（即求解器返回的 x*），因为求解器固定了 x=x_i，
    // 而 solution[0] 才是最优 u*，需要由运动学方程推算 x_{i+1}
    m_data.parametrization(i + 1) =
        std::min(m_data.controllable_sets(i + 1, 1),   // K_{i+1} 上界
                 std::max(m_data.controllable_sets(i + 1, 0),  // K_{i+1} 下界
                          m_data.parametrization(i) + 2 * deltas(i) * solution(0)));
                          //                          ^^^^^^^^^^^^^^^^^^^^^^^^^^
                          //                          状态转移：x_i + 2*Δ_i*u_i*

    TOPPRA_LOG_DEBUG("Ok: u[" << i << "]= " << solution(0) << "x[" << i + 1
                              << "]=" << m_data.parametrization(i + 1));
  }

  return ReturnCode::OK;
};

}  // namespace algorithm
}  // namespace toppra
