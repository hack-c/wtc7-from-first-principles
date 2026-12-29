# make          build the solver and both buildings (about a minute)
# make check    compare the solver with textbook answers and seven real floor fires
# make joint    the detailed girder study (about an hour)
# make page     rebuild docs/index.html from page/
# make view     open the page at http://localhost:8000
PY ?= python3
CC ?= cc
# gcc and most compilers take -march=native; older Apple compilers want -mcpu=native
NATIVE := $(shell echo 'int main(void){return 0;}' | $(CC) -march=native -x c - -o /dev/null 2>/dev/null && echo -march=native || echo -mcpu=native)
FLAGS = -O3 $(NATIVE) -ffast-math -fno-finite-math-only

all: model/solver model/data/wtc7.mesh model/data/omp_l.mesh
model/solver: model/solver.c
	$(CC) $(FLAGS) $< -o $@ -lm
model/data/mesh0.npz: model/build_mesh.py
	cd model && $(PY) build_mesh.py
model/data/wtc7.mesh: model/data/mesh0.npz model/prepare.py
	cd model && $(PY) prepare.py 5.5 data/wtc7_short_seat.mesh && $(PY) prepare.py
model/data/omp_l.mesh: model/meridian.py
	cd model && $(PY) meridian.py
check: all
	cd model && $(PY) checks.py && FLB=0 $(PY) fire_tests.py 4 && FLB=.5 $(PY) fire_tests.py 4
joint/joint_solver: joint/joint_solver.c
	$(CC) $(FLAGS) $< -o $@ -lm
joint: all joint/joint_solver
	cd joint && $(PY) run_joint.py
page:
	cd page && $(PY) build.py
view:
	$(PY) -m http.server -d docs 8000
.PHONY: all check joint page view
