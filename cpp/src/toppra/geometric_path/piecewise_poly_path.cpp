/**
 * @file piecewise_poly_path.cpp
 * @brief 分段多项式路径实现：三次样条与 Hermite 样条的构造与求值
 *
 * PiecewisePolyPath 表示分段多项式曲线 q(s)，支持：
 *   - 三次样条（CubicSpline）：C² 连续，全局解线性方程组
 *   - Hermite 样条（CubicHermiteSpline）：C¹ 连续，逐段独立计算，指定节点处的值和导数
 *
 * ── 多项式表示约定 ───────────────────────────────────────────────────────────
 *
 * 每段 i（区间 [t_i, t_{i+1}]）的多项式为：
 *   q_i(s) = Σ_{k=0}^{d} c_i[k] * (s - t_i)^{d-k}
 *
 * 其中 d 为多项式次数（三次样条 d=3）。系数矩阵 m_coefficients[i] 的形状为 (d+1, ndofs)：
 *   - 行 k 对应 (s-t_i)^{d-k} 的系数
 *   - 列 j 对应第 j 个自由度（关节）
 *   - m_coefficients[i](0, j) = 最高次（d 次）系数
 *   - m_coefficients[i](d, j) = 0 次项（即 q_i(t_i) = positions[i][j]）
 *
 * 这种"降幂"存储顺序与 scipy.interpolate.PPoly 的约定一致。
 *
 * ── 三次样条（CubicSpline）数学推导 ─────────────────────────────────────────
 *
 * 已知 N+1 个控制点 {(t_i, q_i)}，i=0..N，构造 N 段三次多项式使得：
 *   1. 插值：q_i(t_i) = q_i, q_i(t_{i+1}) = q_{i+1}（值连续）
 *   2. 一阶导数连续：q_i'(t_{i+1}) = q_{i+1}'(t_{i+1})
 *   3. 二阶导数连续：q_i''(t_{i+1}) = q_{i+1}''(t_{i+1})
 *   4. 边界条件：指定起止点的一阶或二阶导数
 *
 * 设 m_i = q_i''(t_i)（节点处二阶导数），则方程组为三对角线性系统：
 *   h_{i-1}*m_{i-1} + 2*(h_{i-1}+h_i)*m_i + h_i*m_{i+1} = 3*(Δy_i/h_i - Δy_{i-1}/h_{i-1})
 *
 * 其中 h_i = t_{i+1} - t_i，Δy_i = q_{i+1} - q_i。
 * 解出 {m_i} 后，每段的三次多项式系数由插值条件和 m_i 唯一确定。
 *
 * ── Hermite 样条（CubicHermiteSpline）数学推导 ──────────────────────────────
 *
 * 已知节点处的值 {q_i} 和导数 {v_i}（速度），逐段构造满足：
 *   p_i(t_i) = q_i, p_i'(t_i) = v_i
 *   p_i(t_{i+1}) = q_{i+1}, p_i'(t_{i+1}) = v_{i+1}
 *
 * 四个约束唯一确定三次多项式 p_i(t) = c₀(t-tᵢ)³ + c₁(t-tᵢ)² + c₂(t-tᵢ) + c₃：
 *   c₃ = q_i
 *   c₂ = v_i
 *   c₀ = (v_{i+1}*Δt - 2*Δq + c₂*Δt + 2*c₃) / Δt³  (Δq = q_{i+1}-q_i, Δt = t_{i+1}-t_i)
 *   c₁ = (v_{i+1} - c₂ - 3*c₀*Δt²) / (2*Δt)
 *
 * ── 成员变量 ─────────────────────────────────────────────────────────────────
 *   m_coefficients    — 各段系数矩阵（0 阶导），大小 N
 *   m_coefficients_1  — 各段一阶导系数矩阵（预计算），大小 N
 *   m_coefficients_2  — 各段二阶导系数矩阵（预计算），大小 N
 *   m_breakpoints     — 断点（节点参数值）{t_0, ..., t_N}，大小 N+1
 *   m_degree          — 多项式次数（三次样条 = 3）
 */
#include <toppra/geometric_path/piecewise_poly_path.hpp>

#include <iostream>
#include <iomanip>
#include <ostream>
#include <stdexcept>
#include <string>
#include <array>

#include <Eigen/Dense>
#include <toppra/toppra.hpp>

#ifdef TOPPRA_OPT_MSGPACK
#include <msgpack.hpp>
#endif

namespace toppra {

// ─── BoundaryCond 构造函数重载 ────────────────────────────────────────────────

/// 从 std::vector 构造边界条件（自动转换为 Eigen::Vector）
BoundaryCond::BoundaryCond(int order, const std::vector<value_type> &values_in)
    : order(order), bc_type(Manual) {
  values.resize(values_in.size());
  for (std::size_t i = 0; i < values.size(); i++)
    values(i) = values_in[i];
}

/// 从 Eigen::Vector 构造边界条件
BoundaryCond::BoundaryCond(int order, const Vector values): order(order), values(values), bc_type(Manual){};

/// 从字符串构造边界条件类型（"not-a-knot"/"clamped"/"natural"）
/// "natural"  ：端点二阶导为 0（自然样条，q''(t_0) = q''(t_N) = 0）
/// "clamped"  ：端点一阶导为 0（夹紧样条，q'(t_0) = q'(t_N) = 0，用于从静止出发/停止）
/// "not-a-knot"：三阶导在第二和倒数第二节点处连续（未实现）
BoundaryCond::BoundaryCond(std::string type){
  if (type == "not-a-knot" || type == "notaknot"){
    bc_type = Type::NotAKnot;
  } else if (type == "clamped") {
    bc_type = Type::Clamped;
  } else if (type == "natural") {
    bc_type = Type::Natural;
  } else
    throw std::runtime_error("Unknown bc type" + type);
}

// ─── 三次样条辅助命名空间 ─────────────────────────────────────────────────────
namespace _cubic_spline{

/**
 * @brief 验证三次样条输入并规范化边界条件
 *
 * 验证内容：
 *   - positions 和 times 尺寸匹配
 *   - times 至少有 2 个元素
 *   - 所有 positions 维度一致
 *   - times 严格递增
 *   - 边界条件格式合法（order=1 或 2，values 尺寸正确）
 *
 * 规范化：将 "Clamped"/"Natural" 类型转换为等效的 Manual 类型：
 *   Clamped  → order=1, values=0（零速度端点）
 *   Natural  → order=2, values=0（零加速度端点）
 *
 * @param positions 控制点序列 {q_0, ..., q_N}
 * @param times     节点参数序列 {t_0, ..., t_N}（严格递增）
 * @param bc_type   边界条件（引用，可能被修改以规范化）
 */
void checkInputArgs(const Vectors &positions, const Vector &times,
                    BoundaryCondFull &bc_type) {
  if (positions.size() != times.rows()) {
    throw std::runtime_error(
        "The length of 'positions' doesn't match the length of 'times'.");
  }
  if (times.rows() < 2) {
    throw std::runtime_error("'times' must contain at least 2 elements.");
  }
  for (size_t i = 1; i < positions.size(); i++) {
    if (positions[i].rows() != positions[i - 1].rows()) {
      throw std::runtime_error(
          "The number of elements in each position has to be equal.");
    }
  }
  // 检查 times 严格递增
  Vector dtimes(times.rows() - 1);
  for (auto i = 1u; i < times.rows(); i++) {
    dtimes(i - 1) = times(i) - times(i - 1);
    if (dtimes(i - 1) <= 0) {
      throw std::runtime_error(
          "'times' must be a strictly increasing sequence.");
    }
  }

  // 规范化边界条件
  size_t expected_deriv_size = positions[0].size();  // ndofs
  for (BoundaryCond &bc : bc_type) {
    if (bc.bc_type == BoundaryCond::Clamped){
      // 夹紧：端点速度为 0
      bc.order = 1;
      bc.values.resize(expected_deriv_size);
      bc.values.setZero();
    } else if (bc.bc_type == BoundaryCond::Natural){
      // 自然：端点二阶导为 0
      bc.order = 2;
      bc.values.resize(expected_deriv_size);
      bc.values.setZero();
    }  else if (bc.bc_type == BoundaryCond::NotAKnot) {
      throw std::runtime_error("Boundary condition NotAKnot is not implemented");
    } else if (bc.order != 1 && bc.order != 2) {
      throw std::runtime_error(
          "The specified derivative order must be 1 or 2.");
    } else if (bc.values.size() != expected_deriv_size) {
      throw std::runtime_error("`deriv_value` size " +
                               std::to_string(bc.values.size()) +
                               " is not the expected one " +
                               std::to_string(expected_deriv_size) + ".");
    }
  }
}

/**
 * @brief 计算三次样条各段的多项式系数
 *
 * 算法：
 *   1. 建立三对角矩阵 A 和右端向量 B（对每个自由度 j 独立求解）
 *   2. 插入边界条件（修改 A 的首尾行和 B 的首尾元素）
 *   3. 求解线性方程组 A*X = B，得节点处二阶导数 X = {m_i}
 *   4. 由 {m_i} 计算各段三次多项式系数
 *
 * ── 三对角方程组构造 ───────────────────────────────────────────────────────
 *
 * 对内部节点 i=1..N-1，C² 连续条件给出：
 *   h_{i-1}*m_{i-1} + 2*(h_{i-1}+h_i)*m_i + h_i*m_{i+1}
 *     = 3 * [(q_{i+1}-q_i)/h_i - (q_i-q_{i-1})/h_{i-1}]
 *
 * 对 ndofs 个自由度，B 的每一行对应一个自由度（独立求解），
 * 但系数矩阵 A 对所有自由度相同（只有右端 B 不同）。
 *
 * ── 边界条件插入 ────────────────────────────────────────────────────────────
 *
 * 一阶导数（速度）边界（order=1，指定 q'(t_0)=v_0）：
 *   A 首行：[2h_0, h_0, 0, ...]
 *   B[j](0) = 3 * (q_1[j]-q_0[j])/h_0 - 3 * v_0[j]
 *
 * 二阶导数（加速度）边界（order=2，指定 q''(t_0)=a_0）：
 *   A 首行：[2, 0, 0, ...]
 *   B[j](0) = a_0[j]
 *
 * 末端类似（修改末行）。
 *
 * ── 多项式系数计算 ──────────────────────────────────────────────────────────
 *
 * 已知 m_i = X[j](i)（节点二阶导），段 i 的系数为：
 *   c[0] = (m_{i+1} - m_i) / (3*h_i)                     → (t-t_i)³ 系数
 *   c[1] = m_i                                             → (t-t_i)² 系数
 *   c[2] = (q_{i+1}-q_i)/h_i - h_i/3*(2*m_i + m_{i+1})  → (t-t_i)¹ 系数
 *   c[3] = q_i                                            → (t-t_i)⁰ 系数
 *
 * @param positions    控制点序列
 * @param times        节点参数序列
 * @param bc_type      边界条件（已通过 checkInputArgs 规范化）
 * @param coefficients 输出：各段系数矩阵，大小 N，每个矩阵形状 (4, ndofs)
 */
void computePPolyCoefficients(const Vectors &positions, const Vector &times,
                              const BoundaryCondFull &bc_type,
                              Matrices &coefficients) {
  // 段长度 h(i) = t(i+1) - t(i)
  Vector h(times.rows() - 1);
  for (auto i = 0u; i < h.rows(); i++) {
    h(i) = times(i + 1) - times(i);
  }

  // 构造三对角矩阵 A（(N+1)×(N+1)，对所有自由度共用）
  // 内部节点 i=1..N-1 的方程：h_{i-1}*m_{i-1} + 2*(h_{i-1}+h_i)*m_i + h_i*m_{i+1} = B
  Matrix A = Matrix::Zero(times.rows(), times.rows());
  for (auto i = 1u; i < A.rows() - 1; i++) {
    A.row(i).segment(i - 1, 3) << h(i - 1), 2 * (h(i - 1) + h(i)), h(i);
  }

  // 构造右端向量 B（每个自由度 j 有独立的 B[j]）
  // B[j](i) 对应内部节点 i 的右端：3*(Δq_i/h_i - Δq_{i-1}/h_{i-1}) 的第 j 分量
  Vectors B(positions.at(0).rows());  // 大小 = ndofs
  for (auto i = 0u; i < B.size(); i++) {
    B[i].resize(times.rows());
    for (auto j = 1u; j < A.rows() - 1; j++) {
      // 右端：3*(q_{j+1}[i]-q_j[i])/h_j - 3*(q_j[i]-q_{j-1}[i])/h_{j-1}
      B[i](j) = 3 * (positions[j + 1](i) - positions[j](i)) / h(j) -
                3 * (positions[j](i) - positions[j - 1](i)) / h(j - 1);
    }
  }

  // ── 起始边界条件 ─────────────────────────────────────────────────────────
  if (bc_type[0].order == 1) {
    // 一阶导数边界：q'(t_0) = bc_type[0].values
    // 等式约束来自：2*h_0*m_0 + h_0*m_1 = 3*(q_1-q_0)/h_0 - 3*v_0
    A.row(0).segment(0, 2) << 2 * h(0), h(0);
    for (auto i = 0u; i < B.size(); i++) {
      B[i](0) = 3 * (positions[1](i) - positions[0](i)) / h(0) -
                3 * bc_type[0].values(i);  // v_0[i] 是指定的起始速度分量
    }
  } else if (bc_type[0].order == 2) {
    // 二阶导数边界：q''(t_0) = bc_type[0].values → m_0 = bc_type[0].values
    // 直接设 A[0,0]=2（m_0 的系数），B[i](0) = 2*a_0[i]（目标值）
    // 注：A(0,0)=2 而不是 1 是因为 m_i 表示的是 q''/2（即样条的半二阶导）？
    // 实际：三次样条中 q''(t_i) = 2*m_i，所以 m_i = q''(t_i)/2。
    // 边界条件 q''(t_0) = a_0 → m_0 = a_0/2，但 B[i](0) = a_0[i]，A[0,0]=2
    // 等价于 2*m_0 = a_0 → m_0 = a_0/2 ✓
    A(0, 0) = 2;
    for (auto i = 0u; i < B.size(); i++) {
      B[i](0) = bc_type[0].values(i);
    }
  }

  // ── 终止边界条件 ─────────────────────────────────────────────────────────
  if (bc_type[1].order == 1) {
    // 一阶导数边界：q'(t_N) = bc_type[1].values
    A.row(A.rows() - 1).segment(A.cols() - 2, 2) << h(h.rows() - 1),
        2 * h(h.rows() - 1);
    for (auto i = 0u; i < B.size(); i++) {
      B[i](B[i].rows() - 1) =
          3 * bc_type[1].values(i) - 3 *
                                         (positions[positions.size() - 1](i) -
                                          positions[positions.size() - 2](i)) /
                                         h(h.rows() - 1);
    }
  } else if (bc_type[1].order == 2) {
    // 二阶导数边界：q''(t_N) = bc_type[1].values → m_N = bc_type[1].values/2
    A(A.rows() - 1, A.cols() - 1) = 2;
    for (auto i = 0u; i < B.size(); i++) {
      B[i](B[i].rows() - 1) = bc_type[1].values(i);
    }
  }

  // ── 对每个自由度求解 A*X = B ─────────────────────────────────────────────
  // 系数矩阵 A 相同，只有右端 B 不同 → 可优化为一次分解多次求解（此处未优化）
  // colPivHouseholderQr() 是数值稳定的全旋转 QR 分解，适合三对角矩阵
  Vectors X(positions[0].rows());  // 大小 = ndofs，X[j] 是第 j 自由度的二阶导序列 {m_i}
  for (auto i = 0u; i < X.size(); i++) {
    X[i].resize(times.rows());
    X[i] = A.colPivHouseholderQr().solve(B[i]);
  }

  // ── 由二阶导数序列 X 计算各段多项式系数 ──────────────────────────────────
  // 段 i，自由度 j 的系数：
  //   c(0,j) = (m_{i+1}[j] - m_i[j]) / (3*h_i)    → 三次项系数
  //   c(1,j) = m_i[j]                               → 二次项系数
  //   c(2,j) = Δq_i[j]/h_i - h_i/3*(2*m_i[j]+m_{i+1}[j]) → 一次项系数
  //   c(3,j) = q_i[j]                               → 常数项（插值值）
  for (auto i = 0u; i < coefficients.size(); i++) {
    coefficients[i].resize(4, positions[0].rows());  // (4, ndofs)
    for (auto j = 0u; j < coefficients[i].cols(); j++) {
      coefficients[i](0, j) = (X[j](i + 1) - X[j](i)) / (3 * h(i));
      coefficients[i](1, j) = X[j](i);
      coefficients[i](2, j) = (positions[i + 1](j) - positions[i](j)) / h(i) -
                              h(i) / 3 * (2 * X[j](i) + X[j](i + 1));
      coefficients[i](3, j) = positions[i](j);
    }
  }
}
}  // namespace _cubic_spline

/**
 * @brief 静态工厂方法：从控制点和边界条件构造三次样条路径
 *
 * @param positions 控制点 {q_0, ..., q_N}（大小 N+1，每个向量维度 ndofs）
 * @param times     断点参数 {t_0, ..., t_N}（严格递增）
 * @param bc_type   边界条件（BoundaryCondFull = {初始边界, 终止边界}）
 * @return          构造好的 PiecewisePolyPath 对象
 */
PiecewisePolyPath
PiecewisePolyPath::CubicSpline(const Vectors &positions, const Vector &times,
                               BoundaryCondFull bc_type) {
  Matrices coefficients(times.size() - 1);  // 预分配 N 个段的系数矩阵
  _cubic_spline::checkInputArgs(positions, times, bc_type);
  _cubic_spline::computePPolyCoefficients(positions, times, bc_type, coefficients);
  std::vector<value_type> breakpoints(times.data(), times.data() + times.size());
  return PiecewisePolyPath(coefficients, breakpoints);
}

/**
 * @brief 计算多项式导数的系数矩阵
 *
 * 对次数为 d 的多项式 p(x) = Σ c_k * x^{d-k}，其导数为：
 *   p'(x) = Σ c_k * (d-k) * x^{d-k-1}
 *
 * 在"降幂"表示中，系数矩阵每行对应一个次数：
 *   原始：行 k → x^{d-k}，系数 c_k
 *   导数：行 k → x^{d-k-1}，系数 c_{k-1} * (d-(k-1)) = c_{k-1} * (d-k+1)
 *
 * 实现：将 coefficients.row(i-1) 乘以 (rows - i) 存入 deriv.row(i)
 *   （等价于每一行系数乘以其对应的幂次）
 * 首行（deriv.row(0)）置零（常数项求导为零，且"行 0 的上一行"不存在）。
 *
 * @param coefficients 原多项式系数矩阵，形状 (d+1, ndofs)
 * @return             导多项式系数矩阵，形状 (d+1, ndofs)（首行为零）
 */
Matrix differentiateCoefficients(const Matrix &coefficients) {
  Matrix deriv(coefficients.rows(), coefficients.cols());
  deriv.setZero();
  for (Eigen::Index i = 1; i < coefficients.rows(); i++) {
    // 第 i 行的幂次：原多项式中 row(i-1) 对应 x^{d-(i-1)}，
    // 求导后系数 = row(i-1) * (d-(i-1)) = row(i-1) * (rows-1-(i-1)) = row(i-1) * (rows-i)
    deriv.row(i) = coefficients.row(i - 1) * (coefficients.rows() - i);
  }
  return deriv;
}

/**
 * @brief 构造函数：直接从系数矩阵和断点构造分段多项式路径
 *
 * @param coefficients  各段多项式系数（大小 N），每段形状 (d+1, ndofs)
 * @param breakpoints   断点参数值（大小 N+1），严格递增
 */
PiecewisePolyPath::PiecewisePolyPath(const Matrices & coefficients,
                                     std::vector<value_type> breakpoints)
    : GeometricPath (int(coefficients[0].cols())),  // ndofs = 第一段系数的列数
      m_coefficients(coefficients), m_breakpoints(std::move(breakpoints)),
      m_degree(int(coefficients[0].rows()) - 1) {  // 次数 = 行数 - 1

  checkInputArgs();
  computeDerivativesCoefficients();  // 预计算 1、2 阶导数系数
}

/// 返回路径参数区间 [t_0, t_N]
Bound PiecewisePolyPath::pathInterval() const {
  Bound v;
  v << m_breakpoints.front(), m_breakpoints.back();
  return v;
};

/**
 * @brief 在单个参数值处求路径值（或其导数）
 *
 * 算法：
 *   1. 找到参数 pos 所属的段（findSegmentIndex）
 *   2. 取该段的系数矩阵（getCoefficient，根据 order 选择 0/1/2 阶）
 *   3. 用 Horner 求值（降幂形式）：
 *      v = Σ_k coeff.row(k) * (pos - t_i)^{d-k}
 *
 * @param pos    路径参数值（在 [t_0, t_N] 内）
 * @param order  导数阶数（0/1/2）
 * @return       形状 (ndofs,) 的向量
 */
Vector PiecewisePolyPath::eval_single(value_type pos, int order) const {
  assert(order < 3 && order >= 0);
  Vector v(m_dof);
  v.setZero();
  size_t seg_index = findSegmentIndex(pos);
  auto coeff = getCoefficient(seg_index, order);  // 常引用，无拷贝
  // 降幂 Horner 求值：Σ coeff.row(k) * (pos-t_i)^{d-k}
  for (int power = 0; power < m_degree + 1; power++) {
    v += coeff.row(power) *
         pow(pos - m_breakpoints[seg_index], m_degree - power);
  }
  return v;
}

/**
 * @brief 批量求路径值（逐点调用 eval_single）
 *
 * 注意：系数每次都通过 getCoefficient 获取，效率略低。
 * 若需要批量求值优化（例如 SIMD），可重写此函数。
 *
 * @param positions 参数数组
 * @param order     导数阶数（0/1/2）
 * @return          向量数组，大小与 positions 相同
 */
Vectors PiecewisePolyPath::eval(const Vector &positions, int order) const {
  assert(order < 3 && order >= 0);
  Vectors outputs;
  outputs.resize(positions.size());
  for (auto i = 0u; i < positions.size(); i++) {
    outputs[i] = eval_single(positions(i), order);
  }
  return outputs;
}

/**
 * @brief 查找参数 pos 所属的段索引
 *
 * 使用 std::upper_bound 在 m_breakpoints 中找到第一个 > pos 的位置，
 * 然后减 1 得到 pos 所在段的起始断点索引。
 *
 * 边界处理：
 *   - 若 pos = t_N（最后一个断点），upper_bound 返回 end()，得索引 N，减 1 = N-1（最后一段）
 *   - 若 idx < 0（pos < t_0），夹紧到 0
 *   - 若 idx > N-1（pos > t_N），夹紧到 N-1（最后一段）
 *
 * @param pos 参数值（必须在 [t_0, t_N] 内，否则抛出异常）
 * @return    段索引（0..N-1）
 * @throws    std::runtime_error 若 pos 超出范围
 */
size_t PiecewisePolyPath::findSegmentIndex(value_type pos) const {
  if (pos > m_breakpoints.back() || pos < m_breakpoints[0]) {
    constexpr auto max_precision {std::numeric_limits<value_type>::digits10 + 1};
    std::ostringstream oss;
    oss << std::setprecision(max_precision) << "Position " << pos <<
      " is outside of range [ " << m_breakpoints[0] << ", " << m_breakpoints.back() << ']';
    throw std::runtime_error(oss.str());
  }
  // upper_bound 找第一个严格大于 pos 的元素，其前一个即 pos 所在段的起点
  auto it = std::upper_bound(m_breakpoints.begin(), m_breakpoints.end(), pos);
  auto idx = std::distance(m_breakpoints.begin(), it) - 1;
  if(idx < 0)
    return 0;
  // 最后一点 pos = t_N 时，idx = N（N 段），夹紧到 N-1（最后一段）
  return std::min<size_t>(idx, m_coefficients.size() - 1);
}

/// 验证构造参数合法性（断点数量与段数匹配，断点严格递增）
void PiecewisePolyPath::checkInputArgs() {
  assert(m_coefficients[0].cols() == m_dof);
  assert(m_coefficients[0].rows() == (m_degree + 1));
  if ((1 + m_coefficients.size()) != m_breakpoints.size()) {
    throw std::runtime_error(
        "Number of breakpoints must equals number of segments plus 1.");
  }
  for (size_t seg_index = 0; seg_index < m_coefficients.size(); seg_index++) {
    if (m_breakpoints[seg_index] >= m_breakpoints[seg_index + 1]) {
      throw std::runtime_error("Require strictly increasing breakpoints");
    }
  }
}

/**
 * @brief 预计算各段的一阶和二阶导数系数矩阵
 *
 * 通过两次调用 differentiateCoefficients() 将各段系数微分：
 *   m_coefficients_1[i] = diff(m_coefficients[i])    → 一阶导数系数
 *   m_coefficients_2[i] = diff(m_coefficients_1[i])  → 二阶导数系数
 *
 * 预计算避免每次 eval() 时重复求导，以时间换空间（总存储量增加 2x）。
 */
void PiecewisePolyPath::computeDerivativesCoefficients() {
  m_coefficients_1.reserve(m_coefficients.size());
  m_coefficients_2.reserve(m_coefficients.size());
  for (size_t seg_index = 0; seg_index < m_coefficients.size(); seg_index++) {
    m_coefficients_1.push_back(
        differentiateCoefficients(m_coefficients[seg_index]));
    m_coefficients_2.push_back(
        differentiateCoefficients(m_coefficients_1[seg_index]));
  }
}

/**
 * @brief 根据导数阶数返回对应的系数矩阵
 *
 * @param seg_index 段索引（0..N-1）
 * @param order     导数阶数（0=原始, 1=一阶导, 2=二阶导）
 * @return          系数矩阵的常引用（无拷贝）
 */
const Matrix &PiecewisePolyPath::getCoefficient(size_t seg_index, int order) const {
  switch (order)
  {
    case 0: return m_coefficients.at(seg_index);
    case 1: return m_coefficients_1.at(seg_index);
    case 2: return m_coefficients_2.at(seg_index);
    default: break;
  }
  return m_coefficients_2.at(seg_index);  // 默认返回二阶导（order>2 时）
}

// ─── 序列化/反序列化（可选，需要 msgpack） ────────────────────────────────────

/**
 * @brief 序列化路径到输出流（使用 msgpack 二进制格式）
 *
 * 序列化内容：
 *   1. 各段系数矩阵（转换为 {rows, cols, data} 三元组）
 *   2. 断点数组
 *
 * 编译时需开启 TOPPRA_OPT_MSGPACK。
 */
void PiecewisePolyPath::serialize(std::ostream &O) const {
#ifdef TOPPRA_OPT_MSGPACK
  MatricesData allraw;
  allraw.reserve(m_coefficients.size());
  for (const auto &c : m_coefficients) {
    MatrixData raw{c.rows(), c.cols(), {c.data(), c.data() + c.size()}};
    allraw.push_back(raw);
  }
  msgpack::pack(O, allraw);
  msgpack::pack(O, m_breakpoints);
#endif
}

/**
 * @brief 从输入流反序列化路径（使用 msgpack 二进制格式）
 *
 * 反序列化顺序与 serialize() 对应：先读系数，再读断点。
 * 读取完成后调用 checkInputArgs() 和 computeDerivativesCoefficients() 重建对象状态。
 */
void PiecewisePolyPath::deserialize(std::istream &I) {
#ifdef TOPPRA_OPT_MSGPACK
  std::stringstream buffer;
  buffer << I.rdbuf();
  std::size_t offset = 0;

  // 解包系数矩阵
  auto oh = msgpack::unpack(buffer.str().data(), buffer.str().size(), offset);
  auto obj = oh.get();
  TOPPRA_LOG_DEBUG(obj << "at offset:=" << offset << "/" << buffer.str().size());
  MatricesData x;
  toppra::Matrices new_coefficients;
  obj.convert(x);
  for (auto const &y : x) {
    int nrow, ncol;
    nrow = std::get<0>(y);
    ncol = std::get<1>(y);
    std::vector<value_type> mdata = std::get<2>(y);
    toppra::Matrix m(nrow, ncol);
    for (size_t i = 0; i < mdata.size(); i++) m(i) = mdata[i];
    TOPPRA_LOG_DEBUG(nrow << ncol << mdata.size() << m);
    new_coefficients.push_back(m);
  }

  // 清空当前状态
  reset();
  m_coefficients = new_coefficients;

  // 解包断点数组
  oh = msgpack::unpack(buffer.str().data(), buffer.str().size(), offset);
  obj = oh.get();
  TOPPRA_LOG_DEBUG(obj << "at offset:=" << offset << "/" << buffer.str().size());
  assert(offset == buffer.str().size());
  obj.convert(m_breakpoints);

  TOPPRA_LOG_DEBUG("degree: " << m_degree);
  m_dof = new_coefficients[0].cols();
  m_degree = new_coefficients[0].rows() - 1;
  checkInputArgs();
  computeDerivativesCoefficients();
#endif
}

/// 清空所有系数和断点（用于反序列化前的重置）
void PiecewisePolyPath::reset() {
  m_breakpoints.clear();
  m_coefficients.clear();
  m_coefficients_1.clear();
  m_coefficients_2.clear();
}

// ─── Hermite 样条 ────────────────────────────────────────────────────────────

/**
 * @brief 以 Hermite 插值方式初始化路径（内部实现）
 *
 * Hermite 三次样条：给定节点处的位置 {q_i} 和速度 {v_i}，逐段确定三次多项式。
 *
 * 每段 i（区间 [t_i, t_{i+1}]，步长 Δt = t_{i+1}-t_i）满足：
 *   p(t_i)         = q_i   （起点位置）
 *   p'(t_i)        = v_i   （起点速度）
 *   p(t_{i+1})     = q_{i+1}（终点位置）
 *   p'(t_{i+1})    = v_{i+1}（终点速度）
 *
 * 三次多项式 p(τ) = c₀τ³ + c₁τ²+ c₂τ + c₃（τ = t - t_i）的系数由上述 4 个方程解出：
 *   c₃ = q_i              （p(0) = q_i）
 *   c₂ = v_i              （p'(0) = v_i）
 *   c₀ = (v_{i+1}*Δt - 2*(q_{i+1}-c₃) + c₂*Δt) / Δt³   （解端点方程）
 *   c₁ = (v_{i+1} - c₂ - 3*c₀*Δt²) / (2*Δt)             （解端点速度方程）
 *
 * @param positions  节点位置序列 {q_i}，大小 N+1
 * @param velocities 节点速度序列 {v_i}，大小 N+1
 * @param times      节点时间参数 {t_i}，大小 N+1，严格递增
 */
void PiecewisePolyPath::initAsHermite(const Vectors &positions,
                                      const Vectors &velocities,
                                      const std::vector<value_type> times) {
  reset();
  assert(positions.size() == times.size());
  assert(velocities.size() == times.size());
  TOPPRA_LOG_DEBUG("Constructing new Hermite polynomial");
  m_configSize = m_dof = int(positions[0].size());
  m_degree = 3;  // 三次 Hermite 样条
  m_breakpoints = times;

  for (std::size_t i = 0; i < times.size() - 1; i++) {
    TOPPRA_LOG_DEBUG("Processing segment index: " << i << "/" << times.size() - 1);
    Matrix c(4, m_dof);  // 系数矩阵，4 行（0..3 次项），ndofs 列
    auto dt = times[i + 1] - times[i];
    assert(dt > 0);

    // 由 Hermite 插值条件推导出的系数（τ = t - t_i 坐标系下）：
    c.row(3) = positions.at(i);   // c₃ = q_i（常数项 = 起点位置）
    c.row(2) = velocities.at(i);  // c₂ = v_i（一次项 = 起点速度）
    // c₀ 来自 p(Δt) = q_{i+1} 和 p'(Δt) = v_{i+1} 的联立解
    c.row(0) = (velocities.at(i + 1).transpose() * dt -
                2 * positions.at(i + 1).transpose() + c.row(2) * dt + 2 * c.row(3)) /
               pow(dt, 3);
    // c₁ 来自 p'(Δt) = v_{i+1} 方程，代入已知 c₀、c₂
    c.row(1) = (velocities.at(i + 1).transpose() - c.row(2) - 3 * c.row(0) * dt * dt) /
               (2 * dt);
    m_coefficients.push_back(c);
  }
  checkInputArgs();
  computeDerivativesCoefficients();
}

/// 从位置、速度、时间序列构造 Hermite 样条路径（静态工厂方法）
PiecewisePolyPath PiecewisePolyPath::constructHermite(
    const Vectors &positions, const Vectors &velocities,
    const std::vector<value_type> times) {
  PiecewisePolyPath path;
  path.initAsHermite(positions, velocities, times);
  return path;
}

/// CubicHermiteSpline：constructHermite 的别名（为保持 API 一致性）
PiecewisePolyPath PiecewisePolyPath::CubicHermiteSpline(
    const Vectors &positions, const Vectors &velocities,
    const std::vector<value_type> times) {
  PiecewisePolyPath path;
  path.initAsHermite(positions, velocities, times);
  return path;
}


} // namespace toppra
