#include "zero.hpp"
#include <iostream>

int main() {
    using namespace zero;
    DualArm robot;
    Joints home=Joints::Zero();
    home[3]=-90*deg;
    auto fk=robot.forward({home,home});
    std::array<Options,2> opts;
    for (int i=0;i<2;++i) {
        std::cout << (i==0?"Left":"Right") << " Home (m):\n" << fk[i].tcp.matrix() << '\n';
        if (!fk[i].nsp) return 1;
        opts[i].mode=Mode::NearDir;
        opts[i].direction=fk[i].nsp->col(0);
        opts[i].angle=(i==0?15:-15)*deg;
    }
    auto ik=robot.inverse({fk[0].tcp,fk[1].tcp},{home,home},opts);
    for (int i=0;i<2;++i) {
        if (!ik[i].joints) return 1;
        std::cout << (i==0?"Left":"Right") << " IK (deg): " << ik[i].joints->transpose()/deg
                  << "  swivel error (deg): " << ik[i].directionError/deg << '\n';
    }
    const auto back=robot.forward({*ik[0].joints,*ik[1].joints});
    for (int i=0;i<2;++i)
        std::cout << "TCP residual (m): " << (back[i].tcp.translation()-fk[i].tcp.translation()).norm() << '\n';
}