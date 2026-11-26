FC = gfortran

RELEASE_FLAGS = -std=f95 -O2 -Wall -Wextra -fcheck=all
DEBUG_FLAGS   = -std=f95 -O0 -g -Wall -Wextra -fcheck=all -fbacktrace
FFLAGS ?= $(RELEASE_FLAGS)

SRC = hydraulics.f90 mortality.f90
OBJ = $(SRC:.f90=.o)
OUT = diagnostics.txt endpoint_predicitons.csv  \
exposure_doses.csv hydraulic_trajectories.csv \
parameter_particles.csv parameter_summary.csv \
risk_timeseries.csv endpoint_predictions.csv


debug:
	$(MAKE) clean
	$(MAKE) FFLAGS="$(DEBUG_FLAGS)" hyMort

hyMort: $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ)


%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

run: hyMort
	./hyMort

check:
	python3 verify.py

clean:
	rm -f hyMort *.o *.mod $(OUT)
