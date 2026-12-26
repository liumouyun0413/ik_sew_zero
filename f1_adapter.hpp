#pragma once
#include "zero.hpp"
#include <variant>

// Value conversions only: no vendor ABI, ROS runtime or device state.
namespace zero::f1 {
using Degrees=std::array<double,7>;
using Matrix4=std::array<double,16>;
using Matrix3=std::array<double,9>;
using Row4=Eigen::Matrix<double,4,4,Eigen::RowMajor>;
using Row3=Eigen::Matrix<double,3,3,Eigen::RowMajor>;
struct Forward {
    Matrix4 pose_matrix;
    XYZABC xyzabc;
    std::optional<Matrix3> nsp_matrix;
};
struct Inverse {
    Status status;
    std::optional<Degrees> joint_positions;
    double direction_error_deg;
    bool straight, shoulder_singular;
};
inline Forward fk(const Arm& arm,const Degrees& joints,bool compute_nsp=true) {
    const auto result=arm.forward(Eigen::Map<const Joints>(joints.data())*deg);
    Forward out;
    Eigen::Map<Row4> m(out.pose_matrix.data());
    m=result.tcp.matrix();
    m.block<3,1>(0,3)*=1000;
    out.xyzabc=toXYZABC(result.tcp);
    if (compute_nsp && result.nsp) {
        Eigen::Map<Row3> n(out.nsp_matrix.emplace().data());
        n=*result.nsp;
    }
    return out;
}
inline Inverse ik(const Arm& arm,const std::variant<Matrix4,XYZABC>& target,
                  const Degrees& ref_joints,Mode mode=Mode::NearRef,
                  Vec nsp_params=Vec::Zero(),double nsp_angle=0) {
    Pose t;
    if (const auto* m=std::get_if<Matrix4>(&target)) {
        t.matrix()=Eigen::Map<const Row4>(m->data());
        t.translation()/=1000;
    } else {
        const auto& x=std::get<XYZABC>(target);
        if (!x.allFinite()) return {Status::InvalidInput,std::nullopt,0,false,false};
        t=fromXYZABC(x);
    }
    Options opt;
    opt.mode=mode;
    opt.direction=nsp_params;
    opt.angle=nsp_angle*deg;
    auto solved=arm.inverse(t,Eigen::Map<const Joints>(ref_joints.data())*deg,opt);
    Inverse out{solved.status,std::nullopt,solved.directionError/deg,solved.straight,solved.shoulderSingular};
    if (solved.joints) {
        Eigen::Map<Joints> q(out.joint_positions.emplace().data());
        q=*solved.joints/deg;
    }
    return out;
}
} // namespace zero::f1