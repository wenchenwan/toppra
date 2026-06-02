/**
 * @file geometric_path.cpp
 * @brief GeometricPath 基类实现
 *
 * 实现两个方法：
 *   - eval()：批量求值，默认实现为逐点调用 eval_single()
 *   - proposeGridpoints()：自适应网格点生成算法
 *
 * proposeGridpoints 算法说明：
 *   目标：在路径曲率大的地方加密网格，在曲率小的地方稀疏网格，
 *         以保证用线性/多项式插值逼近路径时的精度均匀。
 *
 *   算法分两阶段：
 *   阶段 1（误差控制）：迭代地对每个线段估计插值误差，
 *                       若误差超过阈值或线段过长，则在中点插入新的网格点
 *   阶段 2（最小点数）：若总点数不足 minNbPoints，持续折半插点直到满足要求
 */
#include "toppra/geometric_path.hpp"
#include "toppra/toppra.hpp"
#include <list>
#include <iterator>
#include <vector>

namespace toppra {

/**
 * @brief 批量求路径值（默认实现：逐点调用 eval_single）
 *
 * 子类可重写此方法以利用 SIMD 或其他批量计算优化。
 *
 * @param positions  路径参数数组（大小 M）
 * @param order      导数阶数（0=位置，1=一阶导，2=二阶导）
 * @return Vectors   大小 M 的向量数组，outputs[i] = eval_single(positions[i], order)
 */
Vectors GeometricPath::eval(const Vector &positions, int order) const {
  Vectors outputs;
  outputs.resize(positions.size());
  for (size_t i = 0; i < positions.size(); i++) {
    outputs[i] = eval_single(positions(i), order);
  }
  return outputs;
};

/**
 * @brief 自适应网格点生成
 *
 * 使用 std::list 存储网格点（频繁中间插入，链表比 vector 效率更高）。
 *
 * 误差估计公式（Taylor 截断误差的上界）：
 *   err_est = 0.5 * max|q''(s_mid)| * dist²
 *
 * 推导：在 s_mid = (s_i + s_{i+1})/2 处，线性插值误差约为：
 *   |q(s_mid) - 线性插值| ≈ |q''(s_mid)| * (dist/2)² / 2 = |q''(s_mid)| * dist² / 8
 * 代码中用 0.5*dist² 作为保守估计（比精确值大约 4 倍）。
 *
 * @param max_err_threshold  最大允许插值误差（默认 1e-4）
 * @param max_iteration      最大迭代次数（默认 100）
 * @param max_seg_length     线段最大长度（超过则强制二分，默认 0.05）
 * @param min_nb_points      最少网格点数（默认 100）
 * @param initialGridpoints  初始网格（空则从 pathInterval 两端开始）
 * @return Vector            建议的网格点数组（严格递增，首尾为路径端点）
 */
Vector GeometricPath::proposeGridpoints(double max_err_threshold, int max_iteration,
    double max_seg_length, int min_nb_points, Vector initialGridpoints) const {

  std::list<value_type> gridpoints;
  const Bound I = pathInterval();  // [s_start, s_end]

  // ── 初始化网格点 ────────────────────────────────────────────────────────────
  if (initialGridpoints.size() == 0) {
    // 未提供初始网格：从路径两端点开始
    gridpoints.push_front(I[1]);  // 先插入终点
    gridpoints.push_front(I[0]);  // 再插入起点（前插，最终顺序为 [I[0], I[1]]）
  } else {
    // 验证初始网格：至少 2 个点
    if (initialGridpoints.size() == 1)
      throw std::invalid_argument("initialGridpoints should be empty or have at least 2 elements");
    int N = initialGridpoints.size() - 1;
    // 验证首尾与路径端点对齐（误差在 TOPPRA_NEARLY_ZERO 内）
    for (int i : {0, 1}) {
      if (std::abs(I[i] - initialGridpoints[i*N]) > TOPPRA_NEARLY_ZERO) {
        std::ostringstream oss;
        oss << "initialGridpoints[" << i*N << "] must be " << I[i]
            << " and not " << initialGridpoints[i*N];
        throw std::invalid_argument(oss.str());
      }
    }
    // 验证严格递增
    if ((initialGridpoints.tail(N).array() <= initialGridpoints.head(N).array()).any())
      throw std::invalid_argument("initialGridpoints should be monotonically increasing.");
    // 逆序插入以还原正序（list 使用 push_front，逆序插入后顺序正确）
    for (int i = N; i >= 0; --i)
      gridpoints.push_front(initialGridpoints[i]);
  }

  // ── 阶段 1：基于误差阈值和最大线段长度细化 ─────────────────────────────────
  for (int iter = 0; iter < max_iteration; iter++) {
    bool add_new_points = false;

    // 遍历所有相邻点对（point, next）
    for (auto point = gridpoints.begin();
         std::next(point, 1) != gridpoints.end();
         point++) {

      auto next = std::next(point, 1);
      value_type p_mid = 0.5 * (*point + *next);  // 中点
      auto dist = (*next - *point);                // 线段长度

      // 策略 1：线段过长，无论误差大小都强制二分
      if (dist > max_seg_length) {
        gridpoints.emplace(next, p_mid);  // 在 next 前插入中点
        add_new_points = true;
        continue;
      }

      // 策略 2：估计插值误差，超过阈值则二分
      // 误差估计：0.5 * max|q''(s_mid)| * dist²（对所有自由度取最大值）
      // eval_single(p_mid, 2) 返回 q''(s_mid)，是维度 ndofs 的向量
      // cwiseAbs().maxCoeff() 取各分量绝对值的最大值
      auto max_err = (0.5 * eval_single(p_mid, 2) * dist * dist).cwiseAbs().maxCoeff();
      if (max_err > max_err_threshold) {
        gridpoints.emplace(next, p_mid);
        add_new_points = true;
        continue;
      }
    }

    // 本轮没有插入新点，说明所有线段都满足条件，提前退出
    if (!add_new_points) break;
  }

  // ── 阶段 2：确保最少点数 ─────────────────────────────────────────────────
  // 每次遍历以步长 2 前进，在每个间隔中插入中点，使总点数近似翻倍
  // 直到总点数 >= min_nb_points
  while (gridpoints.size() < (size_t)min_nb_points) {
    for (auto point = gridpoints.begin();
         std::next(point, 1) != gridpoints.end();
         std::advance(point, 2)) {  // 步长 2：跳过刚插入的新点，避免无限循环
      auto next = std::next(point, 1);
      value_type p_mid = 0.5 * (*point + *next);
      gridpoints.emplace(next, p_mid);
    }
  }

  // ── 转换为 Eigen Vector 返回 ────────────────────────────────────────────────
  std::vector<value_type> result(gridpoints.begin(), gridpoints.end());
  // Eigen::Map 将已有内存块映射为 Eigen 向量（零拷贝）
  return Eigen::Map<toppra::Vector, Eigen::Unaligned>(result.data(), result.size());
}

}  // namespace toppra
