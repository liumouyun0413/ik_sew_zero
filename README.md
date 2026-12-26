# ZERO 1215 双七轴运动学（C++17）

独立离线库。默认求 `waist_yaw_Link` 到 `L_wrist_pitch_link` 或 `R_wrist_pitch_link` 的变换。没有电机、网络、ROS 2、Placo、MuJoCo 或其他机器人 SDK 的运行依赖。**不修改遥操工程，也不下发关节命令。**

## 构建与验证

Linux 依赖 `g++ make libeigen3-dev`，仅 `make check` 还需 `libtinyxml2-dev`。在本目录运行：

```bash
make -j2
./demo
make check
```

生成静态库 `libzero_kinematics.a`。外部调用方使用 C++17，包含 `zero.hpp`（按需加入 `f1_adapter.hpp`），包含路径增加本目录及 Eigen，链接 `-L<本目录> -lzero_kinematics`。只迁移库源码时也可以直接编译 `zero.cpp`。ARM64 必须在目标架构重新编译。测试可用 `make check URDF=/absolute/path/to/model.urdf` 覆盖默认路径。

## 1. 结构和 DH 表

唯一几何数据源：[ZERO URDF](../training_assets/urdf/ZERO_URDF_1215_rl.urdf)。固定参数编入库，运行不读取 URDF；若换模型需重新推导、修改参数并再次对照。左右关节均按下表顺序，不按电机 ID。全零时轴向为 Y X Z Y Z X Y，肩、腕各三轴共点。所有关节原点的 URDF rpy 均为零。角度输入为 URDF 角，不含编码器偏置。

采用**标准 DH**，不是改进 DH。表中角单位为度便于阅读，库内为弧度；长度单位 m。`Arm::dh()` 返回 `{a, alpha, d, offset}`，变量角为 `q[i]+offset`。

|i|URDF 关节|a|α|d|offset|左限位 °|右限位 °|
|---:|---|---:|---:|---:|---:|---|---|
|1|shoulder_pitch|0|−90|0|0|−154…154|同左|
|2|shoulder_roll|0|−90|0|−90|−15…150|−150…15|
|3|shoulder_yaw|0|−90|−U|−90|−150…150|同左|
|4|elbow_pitch|0|90|0|0|−132…0|同左|
|5|wrist_yaw|0|90|−F|90|−90…90|同左|
|6|wrist_roll|0|90|0|90|−45…45|同左|
|7|wrist_pitch|0|0|0|0|−30…30|同左|

角限位表为近似值，边界请直接使用 `lower()` 和 `upper()` 返回的 URDF 原始弧度值。

|侧|肩原点 S（躯干系）|上臂 U|前臂 F|
|---|---|---:|---:|
|L|(-0.0347076987470883, +0.185000000000514, 0.313590926188594)|0.23349999990107|0.20850196075799|
|R|(-0.0347076987470883, −0.185000000000514, 0.313590926188594)|0.233499999901034|0.208501960814501|

DH 不是唯一的。此处 `z0` 对准第一个关节 +Y，`x0` 取 +Z。**不能漏乘首尾固定变换**。以列向量、左乘表示：

```text
B = [0 1 0; 0 0 1; 1 0 0]
A_i = Rz(q_i + offset_i) Tz(d_i) Tx(a_i) Rx(alpha_i)
T_base_TCP = Trans(S) Rot(B) A_1 ... A_7 Rot(Bᵀ) T_wrist_TCP
```

`Frame::Torso` 用表中 S，不是世界系或脚底系；`Frame::Shoulder` 令 S=0，轴方向与躯干平行，并非 DH 第零系。自定义 `Pose` 工具变换为腕到工具，默认单位阵。URDF 腕后还有固定 `left_hand_cam_joint/right_hand_cam_joint`，默认不把相机当作抓取 TCP。雅可比为 6×7，前三行 TCP 线速度、后三行角速度，均在所选基座中表达。

## 2. 逆解与冗余臂角

先消除工具偏置得到腕中心 W。令 `r=|W-S|`、`z=(W-S)/r`，肘点记作 E。由余弦定理和肘限位取唯一负分支：

```text
e = -acos((r²-U²-F²)/(2UF))
h = (r²+U²-F²)/(2r)        ρ = -UF sin(e)/r
E = S + h z + ρ x            x ⟂ z, |x|=1
```

每个臂角确定一组肩部坐标轴：`Zs=(S−E)/U`、`Ys=z×x`、`Xs=Ys×Zs`。对 `[Xs Ys Zs]` 做 Y-X-Z 分解并检查两组肩部解。剩余旋转 `Rw=(Rs Ry(e))ᵀ R目标腕` 做 Z-X-Y 分解，第二组腕解被 roll 限位排除。肩 roll 在 ±90° 时按参考角和权重分配耦合的 pitch、yaw。所有候选都需通过 URDF 位置限位和 DH 回代验算。

`FK::nsp` 约定为右手正交臂角基 `[x, z×x, z]`，第一列是肘相对肩腕轴的径向。这是本库对天机方向引导接口的几何实现，**不是 7×7 雅可比零空间投影，也不保证与专有库的内部坐标约定相同**。

- `NearRef`：把参考上臂方向投影到新肩腕法平面作为起点，最小化 `Σ weights[i]*(q[i]-ref[i])²`。限位关节不跨 ±π 抄近道。连续目标可传上一次有效解。完全伸直时改用绕臂轴旋转自由度，`nsp` 为空。
- `NearDir`：将 `direction` 投影到新肩腕法平面，绕 S→W 按右手定则旋转 `angle`。优先满足方向，其次接近参考关节。方向不可行时取搜索到的最近可行方向，检查 `directionError`；严格应用应自行限定可接受偏差。伸直或方向平行肩腕轴返回 `UndefinedDirection`，零向量为 `InvalidInput`。
- 肘角、肩腕分解是解析的；冗余参数是**一维采样 + 局部细化**，默认 360 个方向，允许 8…36000。`NoFeasibleSample` 不等于严格证明无解，窄限位区间可能漏解，可增大 `samples` 或提供更好的参考。`OutOfReach` 表示腕距已违反几何或肘限位。计算只返回一个优选解，不枚举连续解集。

## 3. 调用示例

单臂，m/rad；双臂示例见 [demo.cpp](demo.cpp)，数组顺序 `[左, 右]`。两臂独立求解，不保证双臂避碰或协同约束。`forward` 对不合法关节抛 `std::invalid_argument`；`inverse` 失败时 `joints` 为空，不可使用未成功一侧。

```cpp
#include "zero.hpp"
using namespace zero;
Arm left(Side::Left);
Joints q=Joints::Zero();
q[3]=-90*deg;
auto fk=left.forward(q);
Pose goal=fk.tcp;
goal.translation().x()+=0.01;
auto solution=left.inverse(goal,q);
if (solution.joints) {
    auto verified=left.forward(*solution.joints);
    // verified.tcp.matrix()：4×4；verified.jacobian：6×7
}
```

F1 风格单位适配（非 ROS 服务）：

```cpp
#include "f1_adapter.hpp"
using namespace zero;
Arm left(Side::Left);
f1::Degrees q{0,0,0,-90,0,0,0};
auto fk=f1::fk(left,q,true);
if (fk.nsp_matrix) {
    const auto& n=*fk.nsp_matrix;
    auto ik=f1::ik(left,fk.pose_matrix,q,Mode::NearDir,Vec(n[0],n[3],n[6]),15);
    // ik.joint_positions：可选的七个度数；也可以传 fk.xyzabc 代替矩阵
}
```

矩阵行优先，平移用 mm。XYZABC 为 `[x,y,z,rx,ry,rz]`，mm/°，明确采用 `Rz(rz) Ry(ry) Rx(rx)`，欧拉角不唯一，对接时优先用矩阵。珞石风格 `toPose7` / `fromPose7` 为 `[x,y,z,qw,qx,qy,qz]`，m，非零四元数归一化。不要直接传 PICO 的 xyzw 顺序。F1 左右编号 0/1，iNex 1/2，不混用，核心接口用 `Side` 枚举。

## 4. 验证与来源

[test.cpp](test.cpp) 通过 TinyXML2 读取原始 URDF，按关节名、父子关系、origin 和 axis 直接连乘，不依赖 DH。固定随机种子，每臂 1000 组 FK + 已知方向 IK（参考为 Home），另 100 组扰动参考 IK；另测手腕工具偏置、雅可比中心差分、肩部奇异、直臂、上下限、不可达、非法变换、方向引导和双臂单侧失败。该测试不代表任意目标成功率，也不验证真实电机零位或安全性。无速度规划、碰撞检测、动力学或硬件控制。

参考的是调用约定和方法，不使用其他机器人的 DH 参数、闭源求解器或二进制：

- [天机 NSP 臂角优化法](../TJ_FX_ROBOT_CONTRL_SDK-master_photo_calibration/天机机械臂逆解（NSP%20臂角优化法）说明文档%20.pdf)、[F1 系统接口清单](../TJ_FX_ROBOT_CONTRL_SDK-master_photo_calibration/F1系统接口清单%20%281%29.pdf)、[双臂 NSP 示例](../TJ_FX_ROBOT_CONTRL_SDK-master_photo_calibration/DEMO_C++/showcase_ik_nsp_two_arms.cpp)、[F1 服务封装](../TJ_FX_ROBOT_CONTRL_SDK-master_photo_calibration/f1_ros2_system/src/motor_ctl/src/kinematics_core.cpp)。
- [iNex 手册 7.4 / 9.9](../rokae-v1.1.1.4_held_com/iNex%20ROS2%20使用手册_V1.1.0.pdf)、[FK/IK/TF 示例](../rokae-v1.1.1.4_held_com/inex-ros2_v1.0.2_1.1.7-held-object-com-1.0.0/inex_ros2_example/src/fk_ik_tf_example_node.cpp)。