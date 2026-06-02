/**
 * @file linear_joint_velocity.cpp
 * @brief 关节速度约束实现
 *
 * 约束形式：v_lower ≤ q̇ ≤ v_upper
 *
 * 转化为 x = ṡ² 的盒约束（无线性不等式部分，纯 Box 约束）：
 *   q̇ = q'(s) * ṡ
 *   → 对每个关节 k：v_lower[k] ≤ q'_k(s)*ṡ ≤ v_upper[k]
 *   → 除以 q'_k(s)（注意符号影响不等号方向）得到 ṡ 的上下界
 *   → 取所有关节约束的交集，再平方得 x = ṡ² 的 [xbound_lower, xbound_upper]
 */
#include <toppra/constraint/linear_joint_velocity.hpp>
#include <toppra/geometric_path.hpp>

namespace toppra {
namespace constraint {

std::ostream& LinearJointVelocity::print (std::ostream& os) const
{
  os << "LinearJointVelocity\n";
  return LinearConstraint::print(os) <<
    "    Lower velocity limit: " << m_lower.transpose() << "\n"
    "    Upper velocity limit: " << m_upper.transpose() << "\n";
}

void LinearJointVelocity::check ()
{
  if (m_lower.size() != m_upper.size())
    throw std::invalid_argument("Velocity limits size must match.");
  if ((m_lower.array() > m_upper.array()).any())
    throw std::invalid_argument("Bad velocity limits.");
}

/**
 * @brief 计算速度约束在各网格点处转化为 x 的盒约束
 *
 * 对每个网格点 s_i：
 *   1. 计算路径一阶导 q'(s_i)（关节速度方向向量）
 *   2. 对每个关节 k，由 v_lower[k] ≤ q'_k * ṡ ≤ v_upper[k] 解出 ṡ 的范围
 *      - q'_k > 0：ṡ ∈ [v_lower[k]/q'_k, v_upper[k]/q'_k]
 *      - q'_k < 0：ṡ ∈ [v_upper[k]/q'_k, v_lower[k]/q'_k]（除以负数翻转）
 *      - q'_k = 0：关节 k 不运动，速度约束对 ṡ 无约束
 *   3. 取所有关节约束的交集得 [ṡ_min, ṡ_max]
 *   4. 平方得 x 的盒约束：x ∈ [max(0, ṡ_min²), ṡ_max²]
 *
 * 注意：a, b, c, F, g 均不用填写（纯盒约束，hasLinearInequalities()=false）
 */
void LinearJointVelocity::computeParams_impl(const GeometricPath& path,
        const Vector& gridpoints,
        Vectors&, Vectors&, Vectors&, Matrices&, Vectors&,  // 线性部分不使用
        Bounds&, Bounds& xbound)
{
  Eigen::Index N_1 = gridpoints.size();
  Eigen::Index ndofs (m_lower.size());
  assert(path.dof() == m_lower.size());

  Vector v, v_inv(ndofs), lb_v(ndofs);
  for (std::size_t i = 0; i < N_1; ++i) {
    // 可选：子类可重写 computeVelocityLimits() 实现时变的速度限制
    computeVelocityLimits(gridpoints[i]);

    // 计算路径一阶导 q'(s_i)：关节速度的方向（单位路径参数的变化量）
    v = path.eval_single (gridpoints[i], 1);
    assert(ndofs == v.size());

    // 逐元素取倒数（后续用于除法，避免重复计算）
    v_inv.noalias() = v.cwiseInverse();

    // 初始化 ṡ 的搜索范围为 [-m_maxsd, +m_maxsd]（m_maxsd 默认为 ∞）
    value_type sdmin = - m_maxsd;
    value_type sdmax =   m_maxsd;

    for (Eigen::Index k = 0; k < ndofs; ++k) {
      if (v[k] > 0) {
        // q'_k > 0：ṡ 与 q̇_k 同向
        //   q̇_k ≤ v_upper[k]  →  ṡ ≤ v_upper[k] / q'_k
        //   q̇_k ≥ v_lower[k]  →  ṡ ≥ v_lower[k] / q'_k
        sdmax = std::min(m_upper[k] * v_inv[k], sdmax);  // 取所有关节上界的最小值（交集）
        sdmin = std::max(m_lower[k] * v_inv[k], sdmin);  // 取所有关节下界的最大值（交集）
      } else if (v[k] < 0) {
        // q'_k < 0：除以负数，不等号方向翻转
        //   q̇_k ≤ v_upper[k]  →  ṡ ≥ v_upper[k] / q'_k（q'_k < 0，翻转）
        //   q̇_k ≥ v_lower[k]  →  ṡ ≤ v_lower[k] / q'_k
        sdmax = std::min(m_lower[k] * v_inv[k], sdmax);
        sdmin = std::max(m_upper[k] * v_inv[k], sdmin);
      } else {
        // q'_k = 0：关节 k 在此处不随路径参数变化（静止）
        // 若速度限制不允许 q̇_k = 0（即 v_upper[k] < 0 或 v_lower[k] > 0），则不可行
        if (m_upper[k] < 0 || m_lower[k] > 0)
          throw std::runtime_error("BoxConstraint is infeasible");
        // 否则此关节对 ṡ 无约束，继续处理下一个关节
      }
    }

    // 将 ṡ 约束转化为 x = ṡ² 的盒约束
    // 下界：若 ṡ_min > 0，则 x_lb = ṡ_min²；否则 x 允许为 0
    xbound[i][0] = 0;
    if (sdmin > 0) xbound[i][0] = sdmin * sdmin;
    // 上界：x_ub = ṡ_max²（ṡ_max 通常为正）
    xbound[i][1] = sdmax * sdmax;
  }
}

} // namespace constraint
} // namespace toppra
