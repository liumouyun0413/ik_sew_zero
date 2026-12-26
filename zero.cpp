#include "zero.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace zero {
namespace {
Rot rx(double a) { return Eigen::AngleAxisd(a,Vec::UnitX()).toRotationMatrix(); }
Rot ry(double a) { return Eigen::AngleAxisd(a,Vec::UnitY()).toRotationMatrix(); }
Rot rz(double a) { return Eigen::AngleAxisd(a,Vec::UnitZ()).toRotationMatrix(); }
bool rigid(const Pose& p) {
    return p.matrix().allFinite() && p.matrix().row(3).isApprox(Eigen::RowVector4d(0,0,0,1),1e-10)
        && (p.linear().transpose()*p.linear()).isApprox(Rot::Identity(),1e-9)
        && std::abs(p.linear().determinant()-1)<1e-9;
}
// At zero, DH z0 is pitch (+Y), x0 is +Z. The same basis occurs after J7.
Rot basis() {
    Rot b;
    b << 0,1,0, 0,0,1, 1,0,0;
    return b;
}
Vec project(const Vec& v,const Vec& axis) { return v-axis.dot(v)*axis; }
double wrap(double a) { return std::remainder(a,2*pi); }
}

Arm::Arm(Side side,Frame frame,Pose wristToTool):tool(wristToTool) {
    if (!rigid(tool) || (side!=Side::Left && side!=Side::Right) ||
        (frame!=Frame::Torso && frame!=Frame::Shoulder)) throw std::invalid_argument("invalid arm or TCP");
    const bool l=side==Side::Left;
    origin << -0.0347076987470883, (l?1:-1)*0.185000000000514, 0.313590926188594;
    if (frame==Frame::Shoulder) origin.setZero();
    const double u=l?0.23349999990107:0.233499999901034;
    const double f=l?0.20850196075799:0.208501960814501;
    constexpr double h=pi/2;
    table={{{0,-h,0,0},{0,-h,0,-h},{0,-h,-u,-h},{0,h,0,0},
            {0,h,-f,h},{0,h,0,h},{0,0,0,0}}};
    lo << -2.687807048, l?-0.261799388:-2.617993878, -2.617993878, -2.303834613,
          -1.570796327,-0.785398163,-0.523598776;
    hi << 2.687807048, l?2.617993878:0.261799388, 2.617993878, 0,
          1.570796327,0.785398163,0.523598776;
}

bool Arm::inLimits(const Joints& q) const {
    return q.allFinite() && (q.array()>=lo.array()).all() && (q.array()<=hi.array()).all();
}

FK Arm::forward(const Joints& q) const {
    if (!inLimits(q)) throw std::invalid_argument("joint outside ZERO URDF limits");
    FK out;
    Pose t=Pose::Identity();
    t.translation()=origin;
    t.linear()=basis();
    for (int i=0;i<7;++i) {
        const auto& row=table[i];
        out.jacobian.col(i).head<3>()=t.translation();
        out.jacobian.col(i).tail<3>()=t.linear().col(2);
        t.rotate(rz(q[i]+row.offset));
        t.translate(Vec(row.a,0,row.d));
        t.rotate(rx(row.alpha));
        if (i==2) out.elbow=t.translation();
    }
    t.rotate(basis().transpose());
    out.wrist=t.translation();
    out.tcp=t*tool;
    for (int i=0;i<7;++i) {
        auto col=out.jacobian.col(i);
        col.head<3>()=col.tail<3>().cross(out.tcp.translation()-col.head<3>());
    }
    const Vec z=(out.wrist-origin).normalized();
    const Vec x=project(out.elbow-origin,z);
    if (x.norm()>1e-9) {
        Rot n;
        n.col(0)=x.normalized(); n.col(1)=z.cross(n.col(0)); n.col(2)=z;
        out.nsp=n;
    }
    return out;
}

IK Arm::inverse(const Pose& target,const Joints& ref,const Options& opt) const {
    IK result;
    if (!rigid(target) || !inLimits(ref) || !opt.weights.allFinite() || (opt.weights.array()<=0).any()
        || !std::isfinite(opt.angle) || opt.samples<8 || opt.samples>36000
        || (opt.mode!=Mode::NearDir && opt.mode!=Mode::NearRef)) return result;
    const Pose wrist=target*tool.inverse();
    const Vec sw=wrist.translation()-origin;
    const double r=sw.norm(), a=-table[2].d, b=-table[4].d;
    const double cosE=(r*r-a*a-b*b)/(2*a*b);
    if (!std::isfinite(cosE) || cosE<std::cos(lo[3])-1e-12 || cosE>1+1e-12) {
        result.status=Status::OutOfReach;
        return result;
    }
    const double e=cosE>=1-1e-14 ? 0 : -std::acos(std::clamp(cosE,-1.,1.));
    result.straight=e==0;
    const Vec z=sw/r;
    const double along=(r*r+a*a-b*b)/(2*r);
    const double radius=-a*b*std::sin(e)/r;
    const Rot seed=ry(ref[0])*rx(ref[1])*rz(ref[2]);
    const bool guided=opt.mode==Mode::NearDir;
    Vec base=project(-seed.col(2),z);
    if (guided) {
        const double norm=opt.direction.norm();
        if (!std::isfinite(norm) || norm<1e-12) return result;
        base=project(opt.direction/norm,z);
        if (result.straight || base.norm()<1e-10) {
            result.status=Status::UndefinedDirection;
            return result;
        }
        base=Eigen::AngleAxisd(opt.angle,z)*base.normalized();
    } else {
        // At full extension the redundant coordinate is axial roll, not elbow position.
        if (result.straight || base.norm()<1e-10) base=project(-seed.col(0),z);
        if (base.norm()<1e-10) base=z.unitOrthogonal();
        base.normalize();
    }
    double best=std::numeric_limits<double>::infinity(), bestPhi=0;
    result.status=Status::NoFeasibleSample;
    auto evaluate=[&](double phi) {
        const Vec radial=Eigen::AngleAxisd(phi,z)*base;
        // In the shoulder frame, upper arm = -Z, forearm = -Ry(e) Z.
        Rot s;
        s.col(2)=-(along*z+radius*radial).normalized();
        s.col(1)=z.cross(radial);
        s.col(0)=s.col(1).cross(s.col(2));
        const Rot w=(s*ry(e)).transpose()*wrist.linear();
        // Z-X-Y wrist: the second Euler branch is outside the roll limits.
        Joints q;
        q[3]=e;
        q[4]=std::atan2(-w(0,1),w(1,1));
        q[5]=std::atan2(w(2,1),std::hypot(w(2,0),w(2,2)));
        q[6]=std::atan2(-w(2,0),w(2,2));
        const double cb=std::hypot(s(0,2),s(2,2));
        auto branch=[&](double pitch,double roll,double yaw) {
            q.head<3>() << wrap(pitch),wrap(roll),wrap(yaw);
            if ((q.array()<lo.array()-1e-9).any() || (q.array()>hi.array()+1e-9).any()) return;
            const Joints candidate=q.cwiseMax(lo).cwiseMin(hi);
            const double cost=((candidate-ref).array().square()*opt.weights.array()).sum();
            const double error=std::abs(wrap(phi));
            if (result.joints && guided && error>result.directionError+1e-12) return;
            if ((!guided || std::abs(error-result.directionError)<1e-12) && cost>=best) return;
            const auto check=forward(candidate);
            if ((check.tcp.translation()-target.translation()).norm()>1e-7 ||
                (check.tcp.linear()-target.linear()).norm()>1e-7) return;
            result.status=Status::Success;
            result.joints=candidate;
            result.shoulderSingular=cb<1e-9;
            result.directionError=guided?error:0;
            best=cost; bestPhi=phi;
        };
        const double roll=std::atan2(-s(1,2),cb);
        if (cb>=1e-9) {
            const double pitch=std::atan2(s(0,2),s(2,2)), yaw=std::atan2(s(1,0),s(1,1));
            branch(pitch,roll,yaw);
            branch(pitch+pi,pi-roll,yaw+pi);
        } else {
            // Y-X-Z gimbal lock: yaw = k + sign(roll)*pitch (mod 2pi).
            const double sign=roll>0 ? 1 : -1;
            for (int turn=-1;turn<=1;++turn) {
                const double k=std::atan2(-s(0,1),s(0,0))+turn*2*pi;
                const double l=std::max(lo[0],sign*((sign>0?lo[2]:hi[2])-k));
                const double h=std::min(hi[0],sign*((sign>0?hi[2]:lo[2])-k));
                if (l>h) continue;
                const double pitch=std::clamp((opt.weights[0]*ref[0]+sign*opt.weights[2]*(ref[2]-k)) /
                                              (opt.weights[0]+opt.weights[2]),l,h);
                branch(pitch,roll,k+sign*pitch);
            }
        }
    };
    double step=2*pi/opt.samples;
    evaluate(0);
    if (result.joints && (guided || best<1e-20)) return result;
    for (int i=1;i<opt.samples;++i) evaluate(i*step);
    for (int i=0;i<20 && result.joints;++i) {
        step*=0.5;
        const double center=bestPhi;
        evaluate(center-step); evaluate(center+step);
    }
    return result;
}

Pose fromXYZABC(const XYZABC& x) {
    if (!x.allFinite()) throw std::invalid_argument("invalid XYZABC");
    Pose t=Pose::Identity();
    t.translation()=x.head<3>()/1000;
    t.linear()=rz(x[5]*deg)*ry(x[4]*deg)*rx(x[3]*deg);
    return t;
}
XYZABC toXYZABC(const Pose& t) {
    if (!rigid(t)) throw std::invalid_argument("invalid pose");
    XYZABC x;
    x << t.translation()*1000,t.linear().eulerAngles(2,1,0).reverse()/deg;
    return x;
}
Pose fromPose7(const Pose7& x) {
    Eigen::Quaterniond q(x[3],x[4],x[5],x[6]);
    Pose t=Pose::Identity();
    t.translation()=Vec(x[0],x[1],x[2]);
    if (!t.translation().allFinite() || !std::isfinite(q.norm()) || q.norm()<1e-12)
        throw std::invalid_argument("invalid pose or quaternion");
    t.linear()=q.normalized().toRotationMatrix();
    return t;
}
Pose7 toPose7(const Pose& t) {
    if (!rigid(t)) throw std::invalid_argument("invalid pose");
    const Eigen::Quaterniond q(t.linear());
    const auto p=t.translation();
    return {p.x(),p.y(),p.z(),q.w(),q.x(),q.y(),q.z()};
}
} // namespace zero