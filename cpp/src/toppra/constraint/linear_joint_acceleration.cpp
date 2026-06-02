/**
 * @file linear_joint_acceleration.cpp
 * @brief 关节加速度约束实现
 *
 * 约束形式：a_lower ≤ q̈ ≤ a_upper
 *
 * 通过运动学关系展开（链式法则）：
 *   q̈ = q'(s)*ü + q''(s)*ṡ²
 *     = q'(s)*u + q''(s)*x      （其中 u = s̈，x = ṡ²）
 *
 * 转化为标准线性约束形式：a_i*u + b_i*x + c_i = v = q̈，F*v ≤ g
 *   a_i = q'(s_i)   （路径一阶导，维度 ndofs）
 *   b_i = q''(s_i)  （路径二阶导，维度 ndofs）
 *   c_i = 0         （无常数偏置）
 *
 * F 矩阵和 g 向量（对所有节点相同，constantF = true）：
 *   F = [I; -I]  ∈ R^{2n×n}
 *   g = [a_upper; -a_lower]  ∈ R^{2n}
 *
 * 等价于：
 *   F*v ≤ g  ⟺  v ≤ a_upper  且  -v ≤ -a_lower  ⟺  a_lower ≤ v ≤ a_upper
 */
#include <toppra/constraint/linear_joint_acceleration.hpp>
#include <toppra/geometric_path.hpp>

namespace toppra {
namespace constraint {

std::ostream& LinearJointAcceleration::print (std::ostream& os) const
{
  os << "LinearJointAcceleration\n";
  return LinearConstraint::print(os) <<
    "    Lower acceleration limit: " << m_lower.transpose() << "\n"
    "    Upper acceleration limit: " << m_upper.transpose() << "\n";
}

void LinearJointAcceleration::check ()
{
  if ((m_lower.array() > m_upper.array()).any())
    throw std::invalid_argument("Bad acceleration limits.");
}

/**
 * @brief 计算加速度约束在各网格点处的线性参数
 *
 * F 和 g 为常量（所有节点共享），a 和 b 逐节点计算（来自路径导数）。
 */
void LinearJointAcceleration::computeParams_impl(const GeometricPath& path,
        const Vector& times,
        Vectors& a, Vectors& b, Vectors& c,
        Matrices& F, Vectors& g,
        Bounds&, Bounds&)
{
  Eigen::Index N_1 = times.size();
  Eigen::Index ndofs (nbVariables());  // 关节自由度数 n

  // ── 构造常量 F 和 g（所有网格点共用，constantF=true） ──────────────────────
  // F = [I ; -I]：上半为 n×n 单位矩阵，下半为 n×n 负单位矩阵
  // 这样 F*v ≤ g 等价于 v ≤ a_upper（上半）且 -v ≤ -a_lower（下半）
  Matrix& _F = F[0];
  _F.   topRows(ndofs).setIdentity();          // 上半：I
  _F.bottomRows(ndofs).setZero();
  _F.bottomRows(ndofs).diagonal().setConstant(-1);  // 下半：-I（对角线置 -1）

  // g = [a_upper; -a_lower]
  Vector& _g = g[0];
  _g.head(ndofs) =  m_upper;   // 前 n 维：加速度上界 a_upper
  _g.tail(ndofs) = -m_lower;   // 后 n 维：加速度下界的负值 -a_lower

  // ── 对每个网格点计算路径导数 ──────────────────────────────────────────────
  assert(ndofs == path.dof());
  for (std::size_t i = 0; i < N_1; ++i) {
    // a[i] = q'(s_i)：路径一阶导，是 u（路径加速度 s̈）的系数
    // 含义：q̈ 中与 u 相关的部分 = q'(s)*u
    a[i] = path.eval_single(times[i], 1);
    assert(a[i].size() == ndofs);

    // b[i] = q''(s_i)：路径二阶导，是 x = ṡ² 的系数
    // 含义：q̈ 中与 x 相关的部分 = q''(s)*x（向心加速度项）
    b[i] = path.eval_single(times[i], 2);
    assert(b[i].size() == ndofs);

    // c[i] = 0：无常数项（加速度约束没有偏置）
    c[i].setZero();
  }
}

} // namespace constraint
} // namespace toppra
