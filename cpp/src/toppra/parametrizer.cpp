/**
 * @file parametrizer.cpp
 * @brief Parametrizer 基类实现：将路径参数化结果转换为时域轨迹
 *
 * Parametrizer 是 TOPPRA 流水线的最后一级：
 *   输入：几何路径 q(s)、网格点 {s_i}、最优路径速度平方 {x_i = ṡ_i²}
 *   输出：时域轨迹 q(t)、q̇(t)、q̈(t)
 *
 * 基类负责：
 *   1. 构造时验证输入合法性（网格严格递增、x≥0、路径端点对齐）
 *   2. 将 vsquared 转换为 vs = √vsquared（路径速度 ṡ_i）
 *   3. 提供统一的 eval/eval_single/pathInterval/validate 接口，内部委托给子类虚函数
 *
 * 子类必须实现：
 *   - eval_impl()     ：根据时间 t 计算 q(t)（或 q̇、q̈）
 *   - pathInterval_impl()：返回时域区间 [t_start, t_end]
 *   - validate_impl() ：验证参数化结果的物理合理性
 *
 * 关键变量约定（贯穿所有 Parametrizer 子类）：
 *   m_path        — 几何路径 q(s)（路径空间参数化）
 *   m_gridpoints  — 路径参数网格 {s_i}，i=0..N
 *   m_vs          — 路径速度 ṡ_i（= √x_i），单位 [s/time]
 */
#include <toppra/parametrizer.hpp>
#include <toppra/toppra.hpp>

namespace toppra {

/**
 * @brief 构造函数：验证输入并初始化基类成员
 *
 * @param path       几何路径 q(s)，路径参数 s ∈ [s_start, s_end]
 * @param gridpoints 网格点数组 {s_0, s_1, ..., s_N}（严格递增）
 * @param vsquared   路径速度平方 {x_0, x_1, ..., x_N}（x_i = ṡ_i² ≥ 0）
 *
 * 验证内容：
 *   - gridpoints 与 vsquared 尺寸相同
 *   - 所有 vsquared[i] ≥ 0（速度平方不能为负）
 *   - gridpoints 严格递增（确保参数唯一）
 *   - 路径起/终点与 gridpoints 首尾一致（误差在 TOPPRA_NEARLY_ZERO 内）
 */
Parametrizer::Parametrizer(GeometricPathPtr path, const Vector& gridpoints,
                           const Vector& vsquared)
    : m_path(path), m_gridpoints(gridpoints) {
  assert(gridpoints.size() == vsquared.size());

  // 将路径速度平方 x_i 转为路径速度 ṡ_i = √x_i
  // 注意：端点速度通常为 0（从静止出发/到静止停止），此处取平方根后也为 0
  m_vs.resize(vsquared.size());
  for (std::size_t i = 0; i < gridpoints.size(); i++) {
    assert(vsquared[i] >= 0);
    m_vs[i] = std::sqrt(vsquared[i]);
    if (i == gridpoints.size() - 1) continue;  // 最后一个点无需检查"下一个点"
    assert(gridpoints[i + 1] > gridpoints[i]);  // 确保严格递增
  }

  // 验证路径端点对齐：几何路径的参数范围应与网格点首尾完全一致
  // 允许 TOPPRA_NEARLY_ZERO（约 1e-10）的数值误差
  assert(std::abs(path->pathInterval()[0] - gridpoints[0]) < TOPPRA_NEARLY_ZERO);
  assert(std::abs(path->pathInterval()[1] - gridpoints[gridpoints.size() - 1]) <
         TOPPRA_NEARLY_ZERO);
}

/**
 * @brief 求单个时间点的轨迹值（便捷接口）
 *
 * 内部将标量 val 包装为单元素向量，调用 eval_impl()，再解包返回。
 * 性能要求不高时使用；批量求值请直接调用 eval()。
 *
 * @param val   时间值 t
 * @param order 导数阶数（0=位置，1=速度，2=加速度）
 * @return      q(t)（order=0），q̇(t)（order=1），或 q̈(t)（order=2）
 */
Vector Parametrizer::eval_single(value_type val, int order) const {
  Vector v{1};
  v << val;
  auto results = eval_impl(v, order);
  return results[0];
}

/**
 * @brief 批量求时域轨迹值
 *
 * 直接委托给子类的 eval_impl()。
 *
 * @param positions 时间数组 {t_0, t_1, ..., t_M}
 * @param order     导数阶数（0/1/2）
 * @return          Vectors，大小 M，results[j] = eval_single(positions[j], order)
 */
Vectors Parametrizer::eval(const Vector& positions, int order) const {
  return eval_impl(positions, order);
}

/**
 * @brief 返回时域区间 [t_start, t_end]
 *
 * 对 Parametrizer 而言，"pathInterval" 实际上是时间区间（非路径参数区间）。
 * t_start 通常为 0，t_end 为最优运动的总时长。
 */
Bound Parametrizer::pathInterval() const { return pathInterval_impl(); }

/**
 * @brief 验证参数化结果的物理合理性
 *
 * 委托给子类的 validate_impl()。
 * 典型检查：速度无异常大幅跳变、中间无零速度停顿点等。
 * @return true 表示结果合理，可以使用；false 表示可能存在数值问题
 */
bool Parametrizer::validate() const { return validate_impl(); }

}  // namespace toppra
