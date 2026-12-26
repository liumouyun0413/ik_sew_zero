CXXFLAGS += -std=c++17 -O2 -Wall -Wextra -Wpedantic
CPPFLAGS += -I/usr/include/eigen3
URDF ?= ../training_assets/urdf/ZERO_URDF_1215_rl.urdf
.PHONY: all check check-trajectory clean
all: libzero_kinematics.a demo
zero.o demo.o test.o: zero.hpp
test.o: f1_adapter.hpp
libzero_kinematics.a: zero.o
	$(AR) rcs $@ $^
demo: demo.o libzero_kinematics.a
	$(CXX) $^ -o $@
test: test.o libzero_kinematics.a
	$(CXX) $^ -ltinyxml2 -o $@
check: test
	./test "$(URDF)"
check-trajectory: test
	./test "$(URDF)" --trajectory
clean:
	$(RM) demo test *.o libzero_kinematics.a