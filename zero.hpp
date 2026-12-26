#pragma once
#include <Eigen/Geometry>
#include <array>
#include <optional>

namespace zero {
using Vec = Eigen::Vector3d;
using Rot = Eigen::Matrix3d;
using Pose = Eigen::Isometry3d;
using Joints = Eigen::Matrix<double,7,1>;
using Jacobian = Eigen::Matrix<double,6,7>;
constexpr double pi = 3.14159265358979323846;
constexpr double deg = pi/180;
enum class Side { Left, Right };
enum class Frame { Torso, Shoulder };
enum class Mode { NearRef, NearDir };
enum class Status { Success, InvalidInput, OutOfReach, NoFeasibleSample, UndefinedDirection };
struct DH { double a, alpha, d, offset; }; // Rz(q+offset) Tz(d) Tx(a) Rx(alpha)
struct FK {
    Pose tcp;
    Vec elbow, wrist;
    Jacobian jacobian; // linear, angular; expressed in selected base
    std::optional<Rot> nsp; // elbow radial, tangent, shoulder-to-wrist
};
struct Options {
    Mode mode=Mode::NearRef;
    Vec direction=Vec::Zero();
    double angle=0; // radians around shoulder -> wrist, NearDir only
    Joints weights=Joints::Ones();
    int samples=360;
};
struct IK {
    Status status=Status::InvalidInput;
    std::optional<Joints> joints;
    bool straight=false, shoulderSingular=false;
    double directionError=0; // radians, NearDir only
};
class Arm {
public:
    explicit Arm(Side side, Frame frame=Frame::Torso, Pose wristToTool=Pose::Identity());
    const std::array<DH,7>& dh() const { return table; }
    const Joints& lower() const { return lo; }
    const Joints& upper() const { return hi; }
    const Vec& shoulder() const { return origin; }
    bool inLimits(const Joints& q) const;
    FK forward(const Joints& q) const;
    IK inverse(const Pose& target, const Joints& reference, const Options& options={}) const;
private:
    Vec origin;
    Pose tool;
    std::array<DH,7> table;
    Joints lo, hi;
};

// RPY convention: Rz(rz) Ry(ry) Rx(rx). XYZ in mm, angles in degrees.
using XYZABC = Eigen::Matrix<double,6,1>;
Pose fromXYZABC(const XYZABC& x);
XYZABC toXYZABC(const Pose& pose);
using Pose7 = std::array<double,7>; // m, quaternion wxyz
Pose fromPose7(const Pose7& x);
Pose7 toPose7(const Pose& pose);

struct DualArm {
    Arm left{Side::Left}, right{Side::Right};
    std::array<FK,2> forward(const std::array<Joints,2>& q) const {
        return {left.forward(q[0]),right.forward(q[1])};
    }
    std::array<IK,2> inverse(const std::array<Pose,2>& goals,const std::array<Joints,2>& refs,
                             const std::array<Options,2>& opts={}) const {
        return {left.inverse(goals[0],refs[0],opts[0]),right.inverse(goals[1],refs[1],opts[1])};
    }
};
} // namespace zero