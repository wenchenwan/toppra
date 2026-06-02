/**
 * @file const_accel.cpp
 * @brief 分段常加速度参数化器实现
 *
 * ConstAccel 假设每个路径段 [s_i, s_{i+1}] 内路径加速度 u_i（= s̈）为常数。
 * 这与 TOPPRA 优化变量 u_i 的物理意义直接吻合，因此是最自然的参数化方式。
 *
 * ── 数学推导 ─────────────────────────────────────────────────────────────────
 *
 * 在段 [s_i, s_{i+1}] 内（对应时间 [t_i, t_{i+1}]），设：
 *   ṡ_i   = m_vs[i]         （段起始路径速度）
 *   ṡ_{i+1} = m_vs[i+1]     （段终止路径速度）
 *   Δs_i  = s_{i+1} - s_i   （路径段长度）
 *
 * 由运动学方程（常加速度 u_i = s̈）：
 *   ṡ(t) = ṡ_i + u_i * (t - t_i)
 *   s(t) = s_i + ṡ_i * (t - t_i) + 0.5 * u_i * (t - t_i)²
 *
 * 由 v² = v₀² + 2*a*Δx，可推导段加速度：
 *   u_i = (ṡ_{i+1}² - ṡ_i²) / (2 * Δs_i)
 *       = 0.5 * (v_{i+1}² - v_i²) / Δs_i        ← process_internals() 中的计算
 *
 * 段持续时间（平均速度公式，适用于常加速度）：
 *   Δt_i = 2 * Δs_i / (ṡ_i + ṡ_{i+1})           ← 距离 / 平均速度
 *
 * 在时间 t = t_i + dt 处（dt ∈ [0, Δt_i]）：
 *   us(t) = u_i
 *   vs(t) = ṡ_i + u_i * dt
 *   ss(t) = s_i + ṡ_i * dt + 0.5 * u_i * dt²    ← evalParams() 中的计算
 *
 * ── 关节轨迹 ─────────────────────────────────────────────────────────────────
 *
 * 已知路径参数 s(t) 后，关节轨迹为：
 *   q(t)  = q(s(t))                               ← 链式法则，order=0
 *   q̇(t)  = q'(s) * ṡ(t)                         ← q' 是路径导数，ṡ 是路径速度
 *   q̈(t)  = q''(s) * ṡ(t)² + q'(s) * s̈(t)       ← 链式法则二阶，order=2
 *          = q''(s) * vs² + q'(s) * us
 *
 * ── 成员变量 ─────────────────────────────────────────────────────────────────
 *   m_ts      — 时间戳数组 {t_0=0, t_1, ..., t_N}，t_{i+1} = t_i + Δt_i
 *   m_us      — 段常加速度数组 {u_0, u_1, ..., u_{N-1}}，大小 N
 *   m_vs      — 路径速度数组 {ṡ_0, ..., ṡ_N}（继承自基类，大小 N+1）
 *   m_gridpoints — 路径网格点 {s_0, ..., s_N}（继承自基类，大小 N+1）
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <stdexcept>
#include <toppra/parametrizer.hpp>
#include <toppra/parametrizer/const_accel.hpp>
#include <toppra/toppra.hpp>

namespace toppra {
namespace parametrizer {

/**
 * @brief 构造函数：初始化基类后立即计算内部参数
 *
 * @param path       几何路径 q(s)
 * @param gridpoints 路径网格点 {s_i}，大小 N+1
 * @param vsquared   最优路径速度平方 {x_i = ṡ_i²}，大小 N+1
 */
ConstAccel::ConstAccel(GeometricPathPtr path, const Vector& gridpoints,
                       const Vector& vsquared)
    : Parametrizer(path, gridpoints, vsquared) {
  process_internals();  // 计算 m_us 和 m_ts
}

/**
 * @brief 预计算所有段的加速度和时间戳
 *
 * 此函数在构造时调用一次，将路径速度序列 {ṡ_i} 转换为：
 *   - m_us[i]：第 i 段的常路径加速度 u_i
 *   - m_ts[i]：第 i 个网格点对应的时间戳 t_i（t_0 = 0）
 *
 * 公式：
 *   u_i     = (ṡ_{i+1}² - ṡ_i²) / (2 * Δs_i)
 *   Δt_i    = 2 * Δs_i / (ṡ_i + ṡ_{i+1})      （平均速度公式）
 *   t_{i+1} = t_i + Δt_i
 *
 * 注意：当 ṡ_i + ṡ_{i+1} = 0 时（两端均为零速度），分母为零会产生 NaN。
 * 但 TOPPRA 算法保证除端点外不存在零速度，因此仅在边界点（i=0, i=N-1）可能
 * 出现 ṡ=0 的情况，此时 Δs=0（路径已到达端点），分母虽为 0 但 Δt=0/0 → NaN。
 * 实际使用中端点速度往往为 0，需确保 Δs_i 同时趋向 0（或预处理时使端点速度略大于 0）。
 */
void ConstAccel::process_internals() {
  m_ts.resize(m_gridpoints.size());   // 时间戳：N+1 个
  m_us.resize(m_gridpoints.size() - 1);  // 段加速度：N 个
  m_ts[0] = 0;  // 初始时间为 0

  for (std::size_t i = 0; i < m_gridpoints.size() - 1; i++) {
    // 路径段长度 Δs_i
    value_type delta_s = m_gridpoints[i + 1] - m_gridpoints[i];

    // 段常加速度：u_i = (v_{i+1}² - v_i²) / (2 * Δs_i)
    // 等价于 u_i = 0.5 * (v_{i+1}*v_{i+1} - v_i*v_i) / Δs_i
    m_us[i] = 0.5 * (m_vs[i + 1] * m_vs[i + 1] - m_vs[i] * m_vs[i]) / delta_s;

    // 段持续时间：Δt_i = 2*Δs_i / (v_i + v_{i+1})（常加速度下的平均速度公式）
    // 推导：Δs = 平均速度 * Δt = (v_i + v_{i+1})/2 * Δt
    //   → Δt = 2*Δs / (v_i + v_{i+1})
    m_ts[i + 1] =
        m_ts[i] + 2 * delta_s / (m_vs[i + 1] + m_vs[i]);
  }
  TOPPRA_LOG_DEBUG("process_internals: ts=" << m_ts.transpose());
  TOPPRA_LOG_DEBUG("process_internals: us=" << m_us.transpose());
  TOPPRA_LOG_DEBUG("process_internals: vs=" << m_vs.transpose());
}

/**
 * @brief 给定时间数组，反查路径参数 s、路径速度 v、路径加速度 u
 *
 * 对每个查询时间 ts[i]，在时间戳数组 m_ts 中找到所属段 k_grid，
 * 然后用常加速度运动学方程求 ss[i]、vs[i]、us[i]。
 *
 * 若 ts[i] 超出 m_ts 的范围（即 ts[i] < m_ts[0] 或 ts[i] > m_ts[N]），
 * 则以边界段的加速度/速度进行外推（extrapolation）。
 * 这在数值误差导致轻微越界时保持行为连续，但不应过度依赖外推。
 *
 * 查找算法：std::lower_bound 在 m_ts[1..N-1] 中找第一个 ≥ ts[i] 的位置，
 * 减去首指针得到段索引 k_grid（比 std::lower_bound 结果再减 1）。
 *
 * @param ts    查询时间数组（应在 [m_ts[0], m_ts[N]] 内）
 * @param ss    输出：对应路径参数 s(t)
 * @param vs    输出：对应路径速度 ṡ(t)
 * @param us    输出：对应路径加速度 u(t)（段内为常数）
 * @return      true（目前总是成功）
 */
bool ConstAccel::evalParams(const Vector& ts, Vector& ss, Vector& vs,
                            Vector& us) const {
  TOPPRA_LOG_DEBUG("evalParams: ts=" << ts.transpose());
  assert (m_ts.size() >= 2);
  ss.resize(ts.size());
  vs.resize(ts.size());
  us.resize(ts.size());

  int k_grid = 0;
  for (std::size_t i = 0; i < ts.size(); i++) {
    // lower_bound 在 m_ts[1..N-1] 中找第一个值 ≥ ts[i] 的迭代器
    // 搜索范围不包括 m_ts[0]（避免 k_grid 成为负值）
    // 也不包括 m_ts[N-1]（避免索引 k_grid+1 越界）
    // 因此最大返回 m_ts[N-1] 的位置，k_grid 最大为 N-2（最后一段）
    auto ptr = std::lower_bound(m_ts.data() + 1, m_ts.data() + m_ts.size() - 1, ts[i]);
    k_grid = ptr - m_ts.data() - 1;  // 段索引：ptr 位置减去首指针偏移 1
    TOPPRA_LOG_DEBUG("ts[i]=" << ts[i] << ", k_grid=" << k_grid);

    // 段内时间偏移 dt = t - t_{k_grid}（可为负值表示外推）
    value_type dt = ts[i] - m_ts[k_grid];

    // 常加速度运动学方程（段内 u_i = m_us[k_grid] 为常数）：
    //   us[i] = u_{k_grid}                           （段内加速度为常数）
    //   vs[i] = ṡ_{k_grid} + u_{k_grid} * dt         （速度线性增长）
    //   ss[i] = s_{k_grid} + ṡ_{k_grid}*dt + 0.5*u_{k_grid}*dt²  （位置二次增长）
    us[i] = m_us[k_grid];
    vs[i] = m_vs[k_grid] + dt * us[i];
    ss[i] = m_gridpoints[k_grid] + dt * m_vs[k_grid] + 0.5 * dt * dt * m_us[k_grid];
  }
  return true;
}

/**
 * @brief 根据时间数组求关节轨迹（位置/速度/加速度）
 *
 * 实现步骤：
 *   1. 调用 evalParams() 得到 s(t)、ṡ(t)、u(t)
 *   2. 边界检查（允许 TOPPRA_REL_TOL/TOPPRA_ABS_TOL 的数值误差）
 *   3. 将 ss 夹紧到路径的合法参数范围（防止数值误差导致路径求值越界）
 *   4. 根据 order 计算关节值：
 *      - order=0：q(t) = q(s(t))                             （位置，链式法则 0 阶）
 *      - order=1：q̇(t) = q'(s) * ṡ(t)                       （速度，链式法则 1 阶）
 *      - order=2：q̈(t) = q''(s) * ṡ(t)² + q'(s) * s̈(t)    （加速度，链式法则 2 阶）
 *
 * 注意 order=1 和 order=2 需要两次路径求导调用（eval(ss, 1) 和 eval(ss, 2)），
 * 其中 eval(ss, 2) 返回路径的二阶导数 q''(s)（曲率项）。
 *
 * @param times  查询时间数组
 * @param order  导数阶数（0/1/2）
 * @return       关节轨迹值数组，大小与 times 相同
 * @throws       std::runtime_error 若 times 超出时域范围（含容差）
 * @throws       std::runtime_error 若 order ≥ 3（未实现）
 */
Vectors ConstAccel::eval_impl(const Vector& times, int order) const {
  Vector ss, vs, us;
  TOPPRA_LOG_DEBUG("eval_impl. order=" << order);
  bool ret = evalParams(times, ss, vs, us);

  // 边界检查：允许相对容差 TOPPRA_REL_TOL 和绝对容差 TOPPRA_ABS_TOL
  // 这约等于 1e-8 秒，对物理轨迹质量几乎无影响
  auto interval = pathInterval_impl();  // 时域区间 [t_start, t_end]
  if ((times.array() < (interval[0] * (1 - TOPPRA_REL_TOL) - TOPPRA_ABS_TOL)).any()) {
    throw std::runtime_error("Request time instances out of numerical lower bounds.");
  }
  else if ((times.array() > (interval[1] * (1 + TOPPRA_REL_TOL) + TOPPRA_ABS_TOL)).any())
  {
    throw std::runtime_error("Request time instances out of numerical upper bounds.");
  }

  // 将 ss 夹紧到路径的合法参数范围 [s_start, s_end]
  // 原因：即使 times 在合法范围内，数值误差仍可能使 ss 略微超出路径参数范围，
  // 导致 m_path->eval(ss, order) 在路径外求值（行为未定义）
  auto path_interval = m_path->pathInterval();
  ss = ss.cwiseMax(path_interval[0]).cwiseMin(path_interval[1]);

  assert(ret);
  switch (order) {
    case 0:
      // 位置：q(t) = q(s(t))，直接用路径求值
      return m_path->eval(ss, 0);

    case 1: {
      // 速度：q̇(t) = q'(s(t)) * ṡ(t)
      // q'(s) 是路径关于参数 s 的一阶导数（关节方向向量）
      // ṡ(t) 是路径速度（标量），两者相乘得关节空间速度
      auto ps = m_path->eval(ss, 1);  // ps[i] = q'(ss[i])，维度 ndofs
      Vectors qd;
      qd.resize(ps.size());
      for (std::size_t i = 0; i < times.size(); i++) {
        qd[i] = ps[i] * vs[i];  // q̇_i = q'(s_i) * ṡ_i（标量乘向量）
      }
      return qd;
    }

    case 2: {
      // 加速度：q̈(t) = q''(s) * ṡ² + q'(s) * s̈
      //   ├── q''(s) * ṡ²  — 向心/曲率项（路径弯曲导致的加速度）
      //   └── q'(s) * s̈   — 切向项（路径速度变化导致的加速度）
      // q''(s) = q 关于路径参数 s 的二阶导数
      // ṡ = vs[i]（路径速度），s̈ = us[i]（路径加速度，段内为常数）
      auto ps  = m_path->eval(ss, 1);  // ps[i]  = q'(ss[i])（一阶导）
      auto pss = m_path->eval(ss, 2);  // pss[i] = q''(ss[i])（二阶导，曲率）
      Vectors qdd;
      qdd.resize(ps.size());
      for (std::size_t i = 0; i < times.size(); i++) {
        qdd[i] = pss[i] * vs[i] * vs[i] + ps[i] * us[i];
        // 等价于：q̈_i = q''(s_i) * ṡ_i² + q'(s_i) * s̈_i
      }
      return qdd;
    }

    default:
      throw std::runtime_error("Order >= 3 is not supported.");
  }
};

/**
 * @brief 验证参数化结果的物理合理性
 *
 * 检查两类异常：
 *   1. 相邻路径速度的归一化差值过大（> 1.0）：表明速度序列有突变，可能是数值问题
 *   2. 中间路径速度接近零（< 1e-5）：表明机器人几乎停止，
 *      这在 TOPPRA 的前向传递中不应出现（端点除外），若出现说明优化存在问题
 *
 * 注意：不检查首末两端点的速度（端点速度为 0 是正常的，表示从静止出发/停止）。
 *
 * @return true  参数化结果合理，可以直接使用
 * @return false 参数化结果可能存在数值问题，建议检查或使用更细的网格
 */
bool ConstAccel::validate_impl() const {
  // 相对于最大速度归一化，避免量纲影响
  auto vs_norm = m_vs / m_vs.maxCoeff();

  for (std::size_t i = 0; i < vs_norm.size() - 1; i++) {
    // 检查相邻归一化速度的差值（过大表示速度突变）
    if (std::abs(vs_norm[i + 1] - vs_norm[i]) > 1) {
      TOPPRA_LOG_DEBUG(
          "Large variation between path velocities detected. v[i+1] - v[i] = "
          << vs_norm[i + 1] - vs_norm[i]);
      return false;
    }

    // 跳过起始端点（vs_norm[0]=0 是正常的）
    if (i == 0) continue;

    // 检查中间点速度不为零（中间点速度极小表示路径中途停止，异常）
    if (vs_norm[i] < 1e-5) {
      TOPPRA_LOG_DEBUG(
          "Very small path velocity detected. Probably a numerical error occured.");
      return false;
    }
  }
  return true;
}

/**
 * @brief 返回时域区间 [t_start, t_end]
 *
 * t_start = m_ts[0] = 0
 * t_end   = m_ts[N] = 总运动时间（所有段 Δt_i 之和）
 */
Bound ConstAccel::pathInterval_impl() const {
  Bound b;
  b << m_ts[0], m_ts[m_ts.size() - 1];
  return b;
}

}  // namespace parametrizer
}  // namespace toppra
