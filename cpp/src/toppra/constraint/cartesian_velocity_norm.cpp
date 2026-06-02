/**
 * @file cartesian_velocity_norm.cpp
 * @brief 笛卡尔速度范数约束实现
 *
 * 约束形式：||v_ee||²_S = v_ee^T * S * v_ee ≤ limit²
 *
 * 其中：
 *   v_ee = J(q) * q̇ = J(q) * q'(s) * ṡ   （末端执行器速度，6D 旋量）
 *   S = 6×6 权重矩阵（可以是选择矩阵，如 diag([1,1,1,0,0,0]) 只约束线速度）
 *
 * 展开加权范数：
 *   v_ee^T * S * v_ee = (J*q'(s)*ṡ)^T * S * (J*q'(s)*ṡ)
 *                     = ṡ² * (J*q'(s))^T * S * (J*q'(s))
 *                     = x * b_i
 *
 * 其中 b_i = (J(q)*q'(s_i))^T * S * (J(q)*q'(s_i)) 是标量（或 1D 向量）
 *
 * 转化为标准约束形式：
 *   a_i = 0（约束只依赖 x，不依赖 u）
 *   b_i = v^T * S * v（v = J*q'，在代码中由 computeVelocity() 计算）
 *   c_i = 0
 *   F = 1（标量恒等）, g = limit
 *
 * 最终约束：b_i * x ≤ limit，即 ṡ² * (J*q')^T*S*(J*q') ≤ limit
 */
#include <toppra/constraint/cartesian_velocity_norm.hpp>
#include <toppra/geometric_path.hpp>

namespace toppra {
namespace constraint {

std::ostream& CartesianVelocityNorm::print (std::ostream& os) const
{
  os << "CartesianVelocityNorm\n";
  return LinearConstraint::print(os) <<
    "    Velocity norm limit: " << m_limit << "\n";
}

void CartesianVelocityNorm::check ()
{
  if (m_limit < 0)
    throw std::invalid_argument("Velocity limit should be positive.");
  if (m_S.rows() != 6 || m_S.cols() != 6)
    throw std::invalid_argument("S matrix should be of size 6x6.");
}

/**
 * @brief 计算笛卡尔速度范数约束在各网格点处的线性参数
 *
 * 对每个网格点 i：
 *   1. 由路径求 q(s_i) 和 q'(s_i)
 *   2. 调用 computeVelocity(q, q') 得到 v = J(q)*q'（6D 速度旋量）
 *   3. 计算 b_i = v^T * S * v（加权范数系数）
 *   4. a_i = 0，c_i = 0，F = 1，g = limit
 *
 * 约束含义：b_i * x ≤ limit，即 ṡ² * ||J*q'||²_S ≤ limit
 */
void CartesianVelocityNorm::computeParams_impl(const GeometricPath& path,
        const Vector& gridpoints,
        Vectors& a, Vectors& b, Vectors& c,
        Matrices& F, Vectors& g,
        Bounds&, Bounds&)
{
  Eigen::Index N_1 = gridpoints.size();

  // ── 常量 F 和 g（若 constantF=true，仅设置一次）──────────────────────────
  // F = 1（标量恒等映射），g = limit（速度范数上界）
  if (constantF()) {
    F[0].setIdentity();     // F = [[1]]（1×1 单位矩阵，因为 v 是标量）
    g[0][0] = m_limit;      // g = [limit]
  }

  // 工作向量（逐点复用，避免重复分配）
  Vector q(path.configSize()),  // 关节配置 q(s_i)（维度可能与 ndofs 不同，如含四元数）
         qdot(path.dof()),      // 路径一阶导 q'(s_i)（关节速度方向）
         v(6),                  // 末端速度旋量 v = J(q)*q'（6D：3 线速度 + 3 角速度）
         S_v(6);                // 加权速度 S*v

  for (std::size_t i = 0; i < N_1; ++i) {
    // 可选：子类可重写 computeVelocityLimit() 实现时变的速度限制
    computeVelocityLimit(gridpoints[i]);

    // 取路径位置和一阶导（q 的维度可能大于 qdot，如 SE(3) 中 q∈R^7 而 qdot∈R^6）
    q    = path.eval_single (gridpoints[i], 0);  // 关节位置
    qdot = path.eval_single (gridpoints[i], 1);  // 路径导数 q'(s)

    // 计算末端速度：v = J(q) * qdot
    // computeVelocity() 由子类实现（如 Pinocchio::computeVelocity）
    computeVelocity(q, qdot, v);

    // 计算加权速度 S_v = S * v（S 是 6×6 权重矩阵）
    S_v = m_S * v;

    // b_i = v^T * S * v = v^T * S_v（标量，存为 1D 向量）
    // 含义：路径速度为 ṡ 时，末端速度范数平方 = b_i * ṡ² = b_i * x
    a[i].setZero();                        // u 的系数为 0（约束不依赖路径加速度）
    b[i].noalias() = v.transpose() * S_v;  // b_i = v^T*S*v（noalias 避免临时量）
    c[i].setZero();                        // 无常数偏置

    // 若速度限制随路径位置变化（constantF=false），每点单独设置
    if (!constantF()) {
      F[i].setIdentity();
      g[i][0] = m_limit;
    }
  }
}

} // namespace constraint
} // namespace toppra
