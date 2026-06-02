/**
 * @file spline.cpp
 * @brief 三次样条参数化器实现
 *
 * Spline 参数化器将 TOPPRA 求得的最优路径速度序列 {x_i = ṡ_i²} 转换为
 * 关于时间的平滑 C² 连续三次样条轨迹 q(t)。
 *
 * ── 与 ConstAccel 的对比 ──────────────────────────────────────────────────────
 *
 * ConstAccel（分段常加速度）：
 *   优点：计算简单，严格遵循最优路径速度；
 *   缺点：加速度在段边界处不连续（C⁰ 但不 C¹），实际机器人执行时可能产生抖动。
 *
 * Spline（三次样条）：
 *   优点：q(t) 是 C² 连续曲线，加速度平滑，控制器更容易跟踪；
 *   缺点：不严格满足 TOPPRA 的最优速度约束（样条拟合引入近似误差）。
 *
 * ── 算法步骤 ─────────────────────────────────────────────────────────────────
 *
 * 构造函数中完成所有预计算：
 *
 * 步骤 1：计算时间网格 t_grid
 *   t_i 由路径速度近似计算：
 *     Δt_i ≈ Δs_i / ((ṡ_i + ṡ_{i+1}) / 2)
 *          = 2 * Δs_i / (ṡ_i + ṡ_{i+1})         （平均速度法，与 ConstAccel 相同）
 *   若某段平均速度 ≈ 0（即 ṡ_i ≈ ṡ_{i+1} ≈ 0），则 Δt_i = 5（防止除以零）
 *   若 Δt_i < TOPPRA_NEARLY_ZERO（接近零），记录该点为"跳过点"
 *
 * 步骤 2：去除时间间隔过小的网格点（skip_ent）
 *   时间间隔 Δt_i 极小时，三次样条拟合在该段上数值不稳定。
 *   逆序删除以保证索引一致性（从后往前删除不影响前面的索引）。
 *
 * 步骤 3：在清理后的时间网格上求路径值 q(s_i)
 *   利用路径对象 m_path->eval() 批量计算各网格点的关节位置向量。
 *
 * 步骤 4：指定端点速度边界条件
 *   init_bc  = (导数 1 阶, q'(s_0) * ṡ_0)  → q̇(t=0) = J(s_0)*ṡ_0
 *   final_bc = (导数 1 阶, q'(s_N) * ṡ_N)  → q̇(t=T) = J(s_N)*ṡ_N
 *   类型 1 表示一阶导数（速度）边界条件（clamp spline）
 *
 * 步骤 5：构造三次样条路径 PiecewisePolyPath
 *   以 {t_i, q_i, 速度边界条件} 为输入，构造 C² 三次样条。
 *   将 m_path 替换为新的样条路径（此后所有 eval 都在时域上直接调用样条）。
 *
 * ── 关键设计：m_path 被替换 ────────────────────────────────────────────────
 *
 * 构造完成后，m_path 不再指向原始几何路径 q(s)，而是指向时域样条 q(t)。
 * 因此 eval_impl() 只需直接调用 m_path->eval(times, order)。
 * 这与 ConstAccel 不同（ConstAccel 保留原始 m_path 并在内部做 s→t 映射）。
 *
 * ── 成员变量 ─────────────────────────────────────────────────────────────────
 *   m_ts      — 清理后的时间网格数组（已去除过小间隔点）
 *   m_path    — 替换为时域三次样条（PiecewisePolyPath），q(t) 的表示
 *   m_vs      — 路径速度 ṡ_i（继承自基类，仅在构造时用于计算时间网格和边界条件）
 *   m_gridpoints — 路径参数网格（继承自基类，仅在构造时用于计算 t_grid）
 */
#include "toppra/toppra.hpp"
#include <toppra/parametrizer/spline.hpp>
#include <toppra/geometric_path/piecewise_poly_path.hpp>

namespace toppra {

namespace parametrizer {

/**
 * @brief 构造函数：计算时间网格，清理退化点，构造时域三次样条
 *
 * @param path       原始几何路径 q(s)（仅在构造时使用，之后被样条替换）
 * @param gridpoints 路径参数网格 {s_i}，大小 N+1
 * @param vsquared   最优路径速度平方 {x_i = ṡ_i²}，大小 N+1
 */
Spline::Spline(GeometricPathPtr path, const Vector& gridpoints, const Vector& vsquared)
    : Parametrizer(path, gridpoints, vsquared) {

        // ── 步骤 1：计算时间网格 t_grid ────────────────────────────────────────
        // t_grid[0] = 0（初始时间），t_grid[i] = Σ_{k=0}^{i-1} Δt_k
        std::vector<value_type> t_grid (gridpoints.rows(), 0);

        // copied_gridpoints：std::vector 副本，方便后续删除退化点
        std::vector<value_type> copied_gridpoints (gridpoints.data(), gridpoints.data() + gridpoints.rows());

        // skip_ent：时间间隔过小（接近零）的点的索引列表
        std::vector<int> skip_ent;

        value_type sd_average, delta_t;
        for (int i = 1; i < t_grid.size(); i++) {
            // 段平均路径速度 ṡ_avg = (ṡ_{i-1} + ṡ_i) / 2
            sd_average = (m_vs[i - 1] + m_vs[i]) / 2;

            if (sd_average > TOPPRA_NEARLY_ZERO) {
                // 正常情况：用平均速度估算段持续时间
                // Δt_i = Δs_i / ṡ_avg = (s_i - s_{i-1}) / ((ṡ_{i-1} + ṡ_i) / 2)
                //       = 2 * Δs_i / (ṡ_{i-1} + ṡ_i)
                delta_t = (gridpoints[i] - gridpoints[i - 1]) / sd_average;
            }
            else {
                // 退化情况：两端速度都接近零（通常不应发生在路径中间）
                // 给一个较大的默认时间步长 5，使样条在此处不会有奇异点
                delta_t = 5;
            }
            t_grid[i] = t_grid[i - 1] + delta_t;

            // 若 Δt_i < TOPPRA_NEARLY_ZERO，该点在时间轴上与前一点几乎重合
            // 三次样条无法处理时间步长为零的情况（会导致奇异矩阵），需删除
            if (delta_t < TOPPRA_NEARLY_ZERO) {
                skip_ent.push_back(i);
            }
        }

        // ── 步骤 2：逆序删除退化点 ─────────────────────────────────────────────
        // 逆序删除的原因：从后往前删，前面点的索引不受影响
        // 若正序删除，每次删除后后续元素的索引都会偏移，导致 skip_ent 中的索引失效
        for (int i = skip_ent.size() - 1; i > -1; i--) {
            t_grid.erase(t_grid.begin() + skip_ent[i]);
            copied_gridpoints.erase(copied_gridpoints.begin() + skip_ent[i]);
        }

        // ── 步骤 3：计算清理后各网格点处的关节位置 ────────────────────────────
        // Eigen::Map 将 std::vector 数据零拷贝映射为 Eigen::Vector
        Vectors q_grid = path->eval(Eigen::Map<Vector>(copied_gridpoints.data(), copied_gridpoints.size()));
        // q_grid[i] = q(copied_gridpoints[i])，维度 ndofs

        // 保存清理后的时间网格（Eigen 格式）
        m_ts = Eigen::Map<Vector>(t_grid.data(), t_grid.size());

        // ── 步骤 4：构造端点速度边界条件 ──────────────────────────────────────
        // 三次样条的"Clamped"（一阶导数指定）边界条件：
        //   q̇(t=0) = q'(s_0) * ṡ_0    （起始速度 = 路径切向量 × 路径速度）
        //   q̇(t=T) = q'(s_N) * ṡ_N    （终止速度 = 路径切向量 × 路径速度）
        //
        // 注：m_vs[0] 和 m_vs.rows()-1 分别是首尾路径速度 ṡ_0 和 ṡ_N
        //     path->eval_single(s, 1) 返回路径一阶导数 q'(s)（维度 ndofs）
        //     两者相乘得关节速度向量 q̇（维度 ndofs）
        Bound path_interval = m_path->pathInterval();
        BoundaryCond init_bc{1, m_path->eval_single(path_interval[0], 1) * m_vs[0]};
        BoundaryCond final_bc{1, m_path->eval_single(path_interval[1], 1) * m_vs[m_vs.rows() - 1]};
        // BoundaryCond 第一个字段 1 表示一阶导数（速度）边界条件
        // 第二个字段是指定的导数值向量

        // ── 步骤 5：构造时域三次样条，替换 m_path ─────────────────────────────
        // PiecewisePolyPath::CubicSpline() 以控制点 {(t_i, q_i)} 和速度边界条件
        // 构造 C² 三次样条（自然变量是时间 t，不再是路径参数 s）
        //
        // 关键：构造后 m_path 指向时域样条，而非原始的路径参数 s 空间路径
        // 之后所有 eval(times, order) 都直接在时域上调用样条，无需 s→t 映射
        m_path =
            std::make_shared<PiecewisePolyPath>(PiecewisePolyPath::CubicSpline(
                q_grid, m_ts, BoundaryCondFull{init_bc, final_bc}));
}

/**
 * @brief 在给定时间数组上求轨迹值
 *
 * 由于构造时 m_path 已被替换为时域三次样条，此处直接委托给样条路径。
 * 样条在时域 [t_0, t_N] 上定义，eval() 会对超出范围的时间进行外推（用边界多项式）。
 *
 * @param times  查询时间数组（通常在 [m_ts[0], m_ts[N]] 内）
 * @param order  导数阶数（0=位置，1=速度，2=加速度）
 * @return       关节轨迹值数组
 */
Vectors Spline::eval_impl(const Vector &times, int order) const {
    return m_path->eval(times, order);
}

/**
 * @brief 验证样条参数化结果
 *
 * 目前总是返回 true（样条构造过程没有失败点可检测）。
 * 若需要更严格的验证，可检查：
 *   - 样条各段的最大速度/加速度是否满足约束（近似满足，因为拟合引入误差）
 *   - 端点速度是否与指定的边界条件一致
 *
 * @return true（总是）
 */
bool Spline::validate_impl() const {
    return true;
}

/**
 * @brief 返回时域区间 [t_start, t_end]
 *
 * t_start = m_ts[0] = 0
 * t_end   = m_ts[N] = 总运动时间（去除退化点后）
 */
Bound Spline::pathInterval_impl() const {
    Bound b;
    b << m_ts[0], m_ts[m_ts.size() - 1];
    return b;
}

}  // namespace parametrizer

}  // namespace toppra
