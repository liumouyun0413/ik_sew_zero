#include "zero.hpp"
#include "f1_adapter.hpp"
#include <tinyxml2.h>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>

using namespace zero;
using namespace tinyxml2;
static void check(bool ok,const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}

static Vec vector3(const char* text) {
    Vec v;
    std::istringstream in(text);
    check(bool(in>>v[0]>>v[1]>>v[2]),"malformed URDF vector");
    return v;
}

// Independent reference: traverse the URDF joints by parent/child, no DH factors.
struct Chain {
    std::array<Pose,7> fixed;
    std::array<Vec,7> axis;
    Chain(XMLElement* robot,const std::string& side,const Arm& arm) {
        std::string link="waist_yaw_Link";
        const char* names[]={"shoulder_pitch","shoulder_roll","shoulder_yaw","elbow_pitch",
                             "wrist_yaw","wrist_roll","wrist_pitch"};
        for (int i=0;i<7;++i) {
            const auto name=side+"_"+names[i]+"_joint";
            auto j=robot->FirstChildElement("joint");
            while (j && name!=j->Attribute("name")) j=j->NextSiblingElement("joint");
            check(j && link==j->FirstChildElement("parent")->Attribute("link"),name);
            link=j->FirstChildElement("child")->Attribute("link");
            const auto o=j->FirstChildElement("origin");
            fixed[i]=Pose::Identity();
            fixed[i].translation()=vector3(o->Attribute("xyz"));
            const Vec r=vector3(o->Attribute("rpy"));
            for (int k=2;k>=0;--k) fixed[i].rotate(Eigen::AngleAxisd(r[k],Vec::Unit(k)));
            axis[i]=vector3(j->FirstChildElement("axis")->Attribute("xyz"));
            auto limit=j->FirstChildElement("limit");
            check(std::abs(arm.lower()[i]-limit->DoubleAttribute("lower"))<1e-12 &&
                  std::abs(arm.upper()[i]-limit->DoubleAttribute("upper"))<1e-12,"limit mismatch: "+name);
        }
        check(link==side+"_wrist_pitch_link","wrong end link");
    }
    Pose at(const Joints& q) const {
        Pose t=Pose::Identity();
        for (int i=0;i<7;++i) t=t*fixed[i]*Eigen::AngleAxisd(q[i],axis[i]);
        return t;
    }
};

// One tick = 0.1 degree. Never reset the reference at a singularity or reversal.
static bool trajectory(const Arm& arm,const Chain& urdf,bool left,bool shoulder,bool guided=false) {
    const int sign=left?1:-1;
    const std::string name=std::string(left?"L ":"R ")+(shoulder?"shoulder":"elbow")+
                           (guided?" NearDir":" NearRef");
    Joints input,previous=Joints::Zero(),peak=Joints::Zero();
    input << 0.35,sign*20*deg,-0.2,-pi/2,0.3,0.1,-0.1;
    const int last=shoulder?200:400;
    double pos=0,rot=0;
    int singularFrames=0, jumps=0;
    for (int i=0;i<=last;++i) {
        const int tick=shoulder?sign*(800+i):-std::abs(300-i);
        input[shoulder?1:3]=tick*deg/10;
        const Pose goal=urdf.at(input);
        if (!i) previous=input;
        Options options;
        if (guided) {
            // Constrain the elbow plane so redundancy cannot avoid the shoulder lock.
            options.mode=Mode::NearDir;
            const Vec sw=(goal.translation()-arm.shoulder()).normalized();
            const Vec se=arm.forward(input).elbow-arm.shoulder();
            options.direction=se-sw.dot(se)*sw;
        }
        const auto ik=arm.inverse(goal,previous,options);
        const auto where=name+" frame "+std::to_string(i);
        check(ik.status==Status::Success && ik.joints && arm.inLimits(*ik.joints),where+" IK/limits");
        const Joints& q=*ik.joints;
        const Pose actual=urdf.at(q);
        pos=std::max(pos,(actual.translation()-goal.translation()).norm());
        rot=std::max(rot,Eigen::AngleAxisd(actual.linear()*goal.linear().transpose()).angle());
        check(pos<1e-7 && rot<1e-7,where+" pose");
        const Joints delta=(q-previous).cwiseAbs()/deg;
        peak=peak.cwiseMax(delta);
        if (delta.maxCoeff()>=0.5) ++jumps;
        if (shoulder && !guided && std::abs(i-100)<=1)
            std::cout << where << " q deg=" << q.transpose()/deg << " step=" << delta.maxCoeff() << '\n';
        if (shoulder) {
            singularFrames+=ik.shoulderSingular;
            if (guided) check(ik.directionError<1e-7 && ik.shoulderSingular==(i==100),where+" shoulder lock");
            if (i==100) std::cout << name << " midpoint J2 deg=" << q[1]/deg << '\n';
        } else {
            singularFrames+=ik.straight;
            check(ik.straight==(i==300) && arm.forward(q).nsp.has_value()==(i!=300),where+" NSP transition");
            check(std::abs(q[3]-input[3])<1e-7,where+" elbow angle");
        }
        previous=q;
    }
    const bool crossed=!shoulder || (sign*previous[1]>pi/2 && singularFrames==1);
    std::cout << (jumps || !crossed ? "FAIL ":"PASS ") << name << " frames=" << last+1
              << " jumps=" << jumps << " singular=" << singularFrames
              << " peak dJ1..7 (deg)=" << peak.transpose() << " max m=" << pos << " rad=" << rot << '\n';
    return !jumps && crossed;
}

int main(int argc,char** argv) try {
    XMLDocument doc;
    const bool runTrajectory=argc==3 && std::string(argv[2])=="--trajectory";
    check(argc==2 || runTrajectory,"usage: ./test <URDF> [--trajectory]");
    check(doc.LoadFile(argv[1])==XML_SUCCESS && doc.FirstChildElement("robot"),"cannot load ZERO URDF");
    if (runTrajectory) {
        bool continuous=true;
        for (Side side:{Side::Left,Side::Right}) {
            const bool left=side==Side::Left;
            Arm arm(side);
            Chain urdf(doc.FirstChildElement("robot"),left?"L":"R",arm);
            continuous &= trajectory(arm,urdf,left,true);
            continuous &= trajectory(arm,urdf,left,true,true);
            continuous &= trajectory(arm,urdf,left,false);
        }
        return continuous?0:1;
    }
    std::mt19937 rng(1215);
    std::uniform_real_distribution<double> uniform(0,1);
    Joints home=Joints::Zero(); home[3]=-pi/2;
    for (Side side:{Side::Left,Side::Right}) {
        const bool left=side==Side::Left;
        Arm arm(side);
        const f1::Degrees ref{0,0,0,-90,0,0,0};
        auto f=f1::fk(arm,ref);
        check(f.nsp_matrix && std::abs(f.pose_matrix[7]-(left?185:-185))<1e-8,"row major mm");
        const auto& n=*f.nsp_matrix;
        auto solution=f1::ik(arm,f.pose_matrix,ref,Mode::NearDir,Vec(n[0],n[3],n[6]),left?15:-15);
        check(solution.joint_positions && solution.direction_error_deg<1e-7,"F1 matrix IK");
        check(f1::ik(arm,f.xyzabc,ref).joint_positions.has_value(),"F1 XYZABC");
        check(f1::ik(arm,f.pose_matrix,ref,Mode::NearDir).status==Status::InvalidInput,"empty direction");
        f.pose_matrix[15]=0;
        check(!f1::ik(arm,f.pose_matrix,ref).joint_positions,"bad last row");
        Chain urdf(doc.FirstChildElement("robot"),left?"L":"R",arm);
        double maxFK=0,maxIK=0,maxRot=0;
        for (int i=0;i<1000;++i) {
            Joints q;
            for (int k=0;k<7;++k) q[k]=arm.lower()[k]+uniform(rng)*(arm.upper()[k]-arm.lower()[k]);
            const Pose goal=urdf.at(q);
            auto fk=arm.forward(q);
            maxFK=std::max(maxFK,(goal.matrix()-fk.tcp.matrix()).norm());
            check(maxFK<1e-12,"URDF vs DH");
            check(fromPose7(toPose7(goal)).matrix().isApprox(goal.matrix(),1e-12),"Pose7 roundtrip");
            check(fromXYZABC(toXYZABC(goal)).matrix().isApprox(goal.matrix(),1e-12),"XYZABC roundtrip");
            check(fk.nsp.has_value(),"unexpected singularity");
            Options opts;
            opts.mode=Mode::NearDir;
            opts.direction=fk.nsp->col(0);
            auto ik=arm.inverse(goal,home,opts);
            check(ik.joints && arm.inLimits(*ik.joints) && ik.directionError<1e-7,"guided IK");
            const auto back=urdf.at(*ik.joints);
            maxIK=std::max(maxIK,(back.translation()-goal.translation()).norm());
            maxRot=std::max(maxRot,Eigen::AngleAxisd(back.linear()*goal.linear().transpose()).angle());
            if (i<100) {
                auto ref=q*0.95+home*0.05;
                auto near=arm.inverse(goal,ref);
                check(near.joints && (urdf.at(*near.joints).matrix()-goal.matrix()).norm()<1e-7,"NearRef IK");
            }
        }
        check(maxIK<1e-7 && maxRot<1e-7,"IK residual");
        std::cout << (left?"L":"R") << " 1000 URDF/FK + guided IK, 100 NearRef: FK matrix " << maxFK
                  << ", IK m " << maxIK << ", IK rad " << maxRot << '\n';
        Pose tool=fromXYZABC((XYZABC()<<10,-25,70,20,-5,13).finished());
        Arm local(side,Frame::Shoulder,tool);
        auto fk=local.forward(home);
        Pose expected=urdf.at(home)*tool;
        expected.translation()-=arm.shoulder();
        check(fk.tcp.matrix().isApprox(expected.matrix(),1e-12),"TCP frame");
        Options opts; opts.mode=Mode::NearDir; opts.direction=fk.nsp->col(0); opts.angle=15*deg;
        auto shifted=local.inverse(expected,home,opts);
        check(shifted.joints && shifted.directionError<1e-9,"swivel solve");
        const Vec radial=Eigen::AngleAxisd(opts.angle,fk.nsp->col(2))*opts.direction;
        check(local.forward(*shifted.joints).nsp->col(0).isApprox(radial,1e-8),"swivel sign");
        for (int k=0;k<7;++k) {
            constexpr double eps=1e-6;
            const auto plus=local.forward(home+eps*Joints::Unit(k)).tcp;
            const auto minus=local.forward(home-eps*Joints::Unit(k)).tcp;
            Eigen::AngleAxisd dr(plus.linear()*minus.linear().transpose());
            check(((plus.translation()-minus.translation())/(2*eps)-fk.jacobian.col(k).head<3>()).norm()<1e-8,"linear J");
            check((dr.axis()*dr.angle()/(2*eps)-fk.jacobian.col(k).tail<3>()).norm()<1e-8,"angular J");
        }
        const auto straight=arm.forward(Joints::Zero());
        auto ik=arm.inverse(straight.tcp,home);
        check(!straight.nsp && ik.straight && ik.joints,"straight fallback");
        check(arm.inverse(straight.tcp,home,opts).status==Status::UndefinedDirection,"straight NSP");
        Joints singular=home; singular[1]=(left?1:-1)*pi/2; singular[0]=0.35; singular[2]=-0.2;
        ik=arm.inverse(urdf.at(singular),singular);
        check(ik.joints && ik.shoulderSingular && ik.joints->isApprox(singular,1e-7),"shoulder singularity");
        for (auto q:{arm.lower(),arm.upper()}) {
            auto edge=arm.inverse(urdf.at(q),q);
            check(edge.joints && arm.inLimits(*edge.joints),"limit pose");
        }
        Pose bad=Pose::Identity(); bad.translation().x()=1;
        check(arm.inverse(bad,home).status==Status::OutOfReach,"too far");
        bad.translation()=arm.shoulder();
        check(arm.inverse(bad,home).status==Status::OutOfReach,"too close");
        bad.linear()(0,0)=-1;
        check(arm.inverse(bad,home).status==Status::InvalidInput,"reflection");
        bad.matrix()(0,0)=NAN;
        check(!arm.inverse(bad,home).joints,"NaN");
    }
    DualArm pair;
    auto goals=pair.forward({home,home});
    goals[1].tcp.translation().z()+=2;
    auto results=pair.inverse({goals[0].tcp,goals[1].tcp},{home,home});
    check(results[0].joints && results[1].status==Status::OutOfReach,"independent arms");
    std::cout << "PASS: DH, IK, NSP, Jacobian, frames, limits, singularities, F1 formats and dual arms\n";
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }