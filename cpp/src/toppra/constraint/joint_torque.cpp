/**
 * @file joint_torque.cpp
 * @brief 关节力矩约束实现
 *
 * 约束形式：tau_lower ≤ τ ≤ tau_upper
 *
 * 由机器人动力学方程：
 *   τ = M(q)*q̈ + C(q,q̇)*q̇ + G(q) + f_c(q,q̇)
 *
 * 代入运动学关系（q̇ = q'(s)*ṡ，q̈ = q'(s)*s̈ + q''(s)*ṡ²）：
 *   τ = M(q)*q'(s)*u + [M(q)*q''(s) + C(q, q'(s)*ṡ)*q'(s)]*x + G(q) + f_c
 *       ^^^^^^^^^^^^^^^^  ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^  ^^^^^^^^^^^
 *           a_i * u              b_i * x                         c_i
 *
 * 通过三次逆动力学调用提取各项系数：
 *   c_i = ID(q, 0,    0   ) = G(q)（重力项，速度加速度为零）
 *   a_i = ID(q, 0,    q')  - c_i  = M(q)*q'(s)（传入 q' 作为"加速度"）
 *   b_i = ID(q, q',   q'') - c_i  = M(q)*q'' + C(q,q')*q'（含科氏力项）
 *
 * 注意 a_i 提取技巧：
 *   ID(q, v=0, a=q') = M(q)*q' + C(q,0)*0 + G(q) = M(q)*q' + G(q)
 *   减去 c_i = G(q) 后得 a_i = M(q)*q'
 *
 * 摩擦力（可选）：
 *   c_i += sign(q'(s)) * friction_coeffs
 */
#include <toppra/constraint/joint_torque.hpp>
#include <toppra/geometric_path.hpp>

namespace toppra {
namespace constraint {

std::ostream& JointTorque::print (std::ostream& os) const
{
  os << "JointTorque\n";
  return LinearConstraint::print(os) <<
    "    Lower torque limit: " << m_lower.transpose() << "\n"
    "    Upper torque limit: " << m_upper.transpose() << "\n";
}

void JointTorque::check ()
{
  if (m_lower.size() != m_upper.size())
    throw std::invalid_argument("Torque limits size must match.");
  if (m_frictionCoeffs.size() != 0 && m_lower.size() != m_frictionCoeffs.size())
    throw std::invalid_argument("Torque limits size and friction vector size must match.");
  if ((m_lower.array() > m_upper.array()).any())
    throw std::invalid_argument("Bad torque limits.");
}

/**
 * @brief 计算力矩约束在各网格点处的线性参数
 *
 * F 和 g 为常量（与加速度约束结构相同，constantF=true）：
 *   F = [I; -I]，g = [tau_upper; -tau_lower]
 *
 * a, b, c 通过三次逆动力学调用计算，逐节点不同。
 */
void JointTorque::computeParams_impl(const GeometricPath& path,
        const Vector& times,
        Vectors& a, Vectors& b, Vectors& c, Matrices& F, Vectors& g,
        Bounds&, Bounds&)
{
  Eigen::Index N = times.size();
  Eigen::Index ndofs (m_lower.size());

  // ── 构造常量 F 和 g（与加速度约束完全相同的结构）──────────────────────────
  // F = [I; -I]，F*τ ≤ g 等价于 tau_lower ≤ τ ≤ tau_upper
  F[0].topRows(ndofs).setIdentity();
  F[0].bottomRows(ndofs).setZero();
  F[0].bottomRows(ndofs).diagonal().setConstant(-1);
  g[0].head(ndofs) =   m_upper;   // 力矩上界
  g[0].tail(ndofs) = - m_lower;   // 力矩下界的负值

  Vector zero = Vector::Zero(ndofs);  // 零向量，用于逆动力学调用时清零速度/加速度

  for (std::size_t i = 0; i < N; ++i) {
    // 从路径中取出当前节点的位置、路径一阶导、路径二阶导
    Vector cfg = path.eval_single(times[i], 0);  // q(s_i)：关节位置（配置）
    Vector vel = path.eval_single(times[i], 1);  // q'(s_i)：路径一阶导（关节速度方向）
    Vector acc = path.eval_single(times[i], 2);  // q''(s_i)：路径二阶导

    assert(cfg.size() == path.configSize());
    assert(vel.size() == ndofs);
    assert(acc.size() == ndofs);

    // ── 提取 c_i：纯重力项 G(q) ─────────────────────────────────────────
    // 速度=0，加速度=0 → τ = M(q)*0 + C(q,0)*0 + G(q) = G(q)
    computeInverseDynamics(cfg, zero, zero, c[i]);

    // ── 提取 a_i = M(q)*q'(s) ────────────────────────────────────────────
    // 速度=0，加速度=vel（q' 作为"加速度"传入）
    // → τ = M(q)*vel + C(q,0)*0 + G(q) = M(q)*q' + G(q)
    // 减去 c_i=G(q) 后得 a_i = M(q)*q'
    computeInverseDynamics(cfg, zero, vel, a[i]);
    a[i] -=  c[i];   // a_i = M(q)*q'

    // ── 提取 b_i = M(q)*q'' + C(q, q'*ṡ)*q' ────────────────────────────
    // 速度=vel（q'），加速度=acc（q''）
    // → τ = M(q)*acc + C(q, vel)*vel + G(q) = M(q)*q'' + C(q,q')*q' + G(q)
    // 减去 c_i=G(q) 后得 b_i = M(q)*q'' + C(q,q')*q'
    // 注意：这里 ṡ=1，实际使用时 b_i 乘以 x=ṡ²（已在求解器层处理）
    computeInverseDynamics(cfg, vel, acc, b[i]);
    b[i] -=  c[i];   // b_i = M(q)*q'' + C(q,q')*q'

    // ── 加入摩擦力（可选）──────────────────────────────────────────────────
    // 摩擦力模型：f_c = sign(q̇) * friction_coeffs = sign(q'*ṡ) * friction_coeffs
    // 近似为：sign(q'(s)) * friction_coeffs（忽略 ṡ 的符号，通常 ṡ ≥ 0）
    if (m_frictionCoeffs.size() > 0)
      c[i].array() += vel.array().sign() * m_frictionCoeffs.array();
  }
}

} // namespace constraint
} // namespace toppra
