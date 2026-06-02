/**
 * @file algorithm.hpp
 * @brief 路径参数化算法的抽象基类
 *
 * 本文件定义了 TOPPRA 算法框架的核心抽象：
 *   - ReturnCode：算法执行状态枚举
 *   - ParametrizationData：算法输出数据容器
 *   - PathParametrizationAlgorithm：算法基类（实现后向传播，前向传播由子类提供）
 *
 * 算法流程（双遍扫描）：
 *   1. 后向传播 computeControllableSets()：从终点向起点，逐节点计算可控集
 *      可控集 K_i = [x_min, x_max] 表示"可以到达终点"的路径速度平方范围
 *   2. 前向传播 computeForwardPass()：由子类实现，在可控集内最大化速度
 *
 * 变量说明（贯穿全项目）：
 *   s   : 路径参数（标量），表示沿路径的位置
 *   ṡ   : ds/dt，路径速度（标量）
 *   ṡ²  : 路径速度的平方，即变量 x（算法的状态变量）
 *   s̈   : d²s/dt²，路径加速度，即控制变量 u
 *   Δ_i : s_{i+1} - s_i，相邻网格点间距
 *   状态转移方程：x_{i+1} = x_i + 2 * Δ_i * u_i
 */
#ifndef TOPPRA_ALGORITHM_HPP
#define TOPPRA_ALGORITHM_HPP

#include <stdexcept>
#include <sstream>
#include <toppra/constraint.hpp>
#include <toppra/geometric_path.hpp>
#include <toppra/solver.hpp>
#include <toppra/toppra.hpp>

namespace toppra {

/// 路径参数化算法的返回状态码
enum class ReturnCode {
  /// 计算成功
  OK = 0,

  /// 未知错误
  ERR_UNKNOWN = 1,

  /// 后向传播失败：问题可能不可行（约束之间相互冲突，或路径无法在给定约束内执行）
  ERR_FAIL_CONTROLLABLE = 2,

  /// 前向传播失败：通常由数值误差导致（如初始速度过大超出可控集）
  ERR_FAIL_FORWARD_PASS = 3,

  /// 算法尚未初始化（未调用 computePathParametrization 或初始化失败）
  ERR_UNINITIALIZED = 4,

  /// 可行集计算失败（computeFeasibleSets 返回此码）
  ERR_FAIL_FEASIBLE = 5,
};

/**
 * @brief 算法输出数据容器
 *
 * 存储 computePathParametrization() 的所有输出结果。
 * 用户通过 getParameterizationData() 获取此结构。
 */
struct ParametrizationData {
  /// 离散化网格点 [s_0, s_1, ..., s_N]，大小为 N+1
  Vector gridpoints;

  /// 时间最优路径速度平方序列 [x_0*, x_1*, ..., x_N*]，大小为 N+1
  /// x_i* = ṡ_i*²，即第 i 个网格点处的最优路径速度平方
  /// 通过 sqrt(parametrization[i]) 可得路径速度 ṡ_i*
  Vector parametrization;

  /// 可控集矩阵，形状 (N+1, 2)，每行为 [x_min_i, x_max_i]
  /// K_i = [x_min_i, x_max_i] 表示：在第 i 点以此范围内的速度运动，
  /// 存在合法控制序列使机器人在满足约束的前提下到达终点
  Matrix controllable_sets;

  /// 可行集矩阵，形状 (N+1, 2)，仅调用 computeFeasibleSets() 后有效
  /// 可行集是当前节点处所有满足约束的 x 值范围（不考虑是否能到达终点）
  Matrix feasible_sets;

  /// 算法返回状态，初始值为 ERR_UNINITIALIZED
  ReturnCode ret_code = ReturnCode::ERR_UNINITIALIZED;
};

/**
 * @brief 时间参数化算法抽象基类
 *
 * 本类实现了 TOPPRA 算法的公共部分：
 *   - 初始化（网格点生成、求解器初始化）
 *   - 后向传播（computeControllableSets）
 *   - 可行集计算（computeFeasibleSets）
 *
 * 子类需实现 computeForwardPass()，根据不同优化目标执行前向扫描。
 * 目前唯一内置子类是 algorithm::TOPPRA（最大化路径速度 = 时间最优）。
 *
 * 典型使用方式：
 * @code
 *   auto algo = algorithm::TOPPRA({vc, ac}, path);
 *   algo.setN(100);
 *   algo.computePathParametrization(0, 0);
 *   auto data = algo.getParameterizationData();
 * @endcode
 */
class PathParametrizationAlgorithm {
 public:
  /**
   * @brief 构造算法实例
   * @param constraints  约束列表（速度/加速度/力矩等），通过 move 语义转移所有权
   * @param path         几何路径（共享指针，算法不拥有路径）
   */
  PathParametrizationAlgorithm(LinearConstraintPtrs constraints,
                               const GeometricPathPtr &path);

  /**
   * @brief 设置离散化段数 N
   *
   * 算法将路径 [s_start, s_end] 均匀划分为 N 段（N+1 个网格点）。
   * 设置后算法标记为"未初始化"，下次调用 computePathParametrization 时重新初始化。
   *
   * @param N  段数。特殊值 0 表示由算法自动选择（调用 path->proposeGridpoints()）
   */
  void setN(int N) { m_N = N; m_initialized = false; };

  /**
   * @brief 手动指定网格点
   *
   * 覆盖 setN() 的等距网格策略，使用用户提供的不均匀网格。
   * 网格点必须严格递增，且首尾与路径端点对齐（在 TOPPRA_NEARLY_ZERO 容差内）。
   *
   * @param gridpoints 网格点向量，大小 N+1，其中 N 由此向量自动推断
   * @throws std::invalid_argument 若网格点不合法
   */
  void setGridpoints(const Vector& gridpoints);

  /**
   * @brief 设置 LP/QP 求解器
   *
   * 默认求解器由编译选项决定（优先级：qpOASES > GLPK > Seidel）。
   * 可在运行时替换，例如切换为不同的求解器后端。
   *
   * @param solver  求解器共享指针
   */
  void solver(SolverPtr solver) { m_solver.swap(solver); };

  /**
   * @brief 获取算法计算结果
   * @return 包含网格点、最优速度、可控集等的数据结构
   */
  const ParametrizationData& getParameterizationData() const { return m_data; };

  /**
   * @brief 计算路径的时间参数化（主入口）
   *
   * 执行完整的双遍扫描：
   *   1. initialize()：设置网格点，初始化求解器（计算约束参数）
   *   2. computeControllableSets()：后向传播，计算每点的可控集
   *   3. computeForwardPass()：前向传播（子类实现），计算最优速度
   *
   * @param vel_start  起点路径速度 ṡ(0)（非平方，线性速度）
   * @param vel_end    终点路径速度 ṡ(T)（非平方，线性速度）
   * @return ReturnCode::OK 表示成功，否则查看 getErrorMessage()
   */
  virtual ReturnCode computePathParametrization(value_type vel_start = 0,
                                                value_type vel_end = 0);

  /**
   * @brief 仅计算可行集（不执行完整参数化）
   *
   * 可行集 F_i = [x_min, x_max] 表示当前节点处约束允许的 x 范围，
   * 不考虑是否能到达终点（与可控集区别）。
   * 主要用于分析和可视化，判断路径在哪些位置受约束最紧。
   *
   * @return ReturnCode
   */
  ReturnCode computeFeasibleSets();

  /**
   * @brief 设置 x = ṡ² 的初始盒约束
   *
   * 默认值 [0, 100]。设置较小的上界可以帮助某些求解器（如 ECOS）避免数值问题。
   * 若路径速度确实需要超过 10 rad/s（即 x > 100），应调大此值。
   *
   * @param xbound  [x_min, x_max]
   */
  void setInitialXBounds (const Bound& xbound) { m_initXBound = xbound; }

  /**
   * @brief 获取最近一次失败的详细错误信息
   * @return 错误描述字符串（失败时包含节点索引和约束状态）
   */
  std::string getErrorMessage() const { return m_errorStream.str(); }

  virtual ~PathParametrizationAlgorithm() {}

 protected:
  /**
   * @brief 初始化算法内部状态
   *
   * 执行以下步骤：
   *   1. 确定网格点（均匀分布或用户指定或自动生成）
   *   2. 分配 parametrization、controllable_sets、feasible_sets 数组
   *   3. 调用 m_solver->initialize() 计算所有约束参数
   *
   * 已初始化时直接返回（通过 m_initialized 标志避免重复计算）。
   */
  virtual void initialize();

  /**
   * @brief 前向传播（纯虚函数，子类实现）
   *
   * 在 computeControllableSets() 完成后，子类实现此方法执行前向扫描。
   * 不同子类可以实现不同的优化目标：
   *   - TOPPRA：最大化路径速度（时间最优）
   *   - 其他可能的子类：最小化能量、平滑速度等
   *
   * @param vel_start  起点路径速度 ṡ(0)（线性速度，非平方）
   * @return ReturnCode
   */
  virtual ReturnCode computeForwardPass(value_type vel_start) = 0;

  /**
   * @brief 后向传播：计算各节点的可控集
   *
   * 从终点 N 向起点 0 倒序迭代，每步求解两个 2D LP：
   *   - 最大化 x_i（上界）
   *   - 最小化 x_i（下界）
   * 约束包括：当前节点约束 + 动态约束（x_{i+1} = x_i + 2Δ_i u_i ∈ K_{i+1}）
   *
   * @param vel_ends  终点速度约束 [ṡ_N_min, ṡ_N_max]（线性速度，内部会平方）
   * @return ReturnCode
   */
  ReturnCode computeControllableSets(const Bound &vel_ends);

  // ─── 成员变量 ────────────────────────────────────────────────────────────────

  /// 约束列表（速度/加速度/力矩等，由构造函数传入）
  LinearConstraintPtrs m_constraints;
  /// 几何路径（共享所有权，不由算法独占）
  GeometricPathPtr m_path;
  /// LP/QP 求解器（可在运行时替换）
  SolverPtr m_solver;

  /// 错误信息流（失败时写入诊断信息，通过 getErrorMessage() 获取）
  std::stringstream m_errorStream;

  /// 算法输出数据容器（通过 getParameterizationData() 返回）
  ParametrizationData m_data;

  /// 离散化段数（网格点数 = m_N + 1），默认 100
  int m_N = 100;

  /// 初始化标志：false 表示需要重新初始化（setN/setGridpoints 后重置为 false）
  int m_initialized = false;

  /**
   * @brief x = ṡ² 的初始盒约束，默认 [0, 100]
   *
   * 该上界限制了路径速度最大为 sqrt(100) = 10 rad/s（或 m/s）。
   * 此硬编码上界是为了防止某些 LP/QP 求解器在 x 过大时出现数值不稳定。
   * 理想情况下应由各求解器内部处理，见 issue #156。
   */
  Bound m_initXBound = {0, 100};
};

}  // namespace toppra

#endif
