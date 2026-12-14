# Build-only rules. All execution is registered in hawaii_test.exe.
TEST_SUPPORT := build/test-support
REGRESSION_OBJECTS := $(addprefix $(TEST_SUPPORT)/,registry.o nmz.o linear_atoms_driver.o \
    envelopes.o dipoles.o checkpoints.o model_correlation.o gordon_scattering.o gordon_solver.o gordon_driver.o \
    flux_sampling.o)
ENVELOPE_TEST_LIBS := $(addprefix $(TEST_SUPPORT)/,valid1.so valid2.so valid3.so valid5.so nan.so missing.so rotors.so lifecycle.so)
DIPOLE_HOOK_LIBS := $(addprefix $(TEST_SUPPORT)/,dipole1.so dipole2.so)
DIPOLE_TEST_LIBS := $(DIPOLE_HOOK_LIBS) $(TEST_SUPPORT)/dipole-free-only.so $(TEST_SUPPORT)/dipole-pes5.so

$(TEST_SUPPORT):
	mkdir -p $@

build/hawaii_test.o: src/hawaii_test.c tests/support/registry.h Makefile tests/support/Makefile | build
	$(CC) $(FLAGS) -isystem ./thirdparty/ -MMD -MP -c $< -o $@

$(TEST_SUPPORT)/%.o: tests/support/%.cpp tests/support/Makefile Makefile $(wildcard Makefile.config) | $(TEST_SUPPORT)
	$(CXX) -std=c++17 $(FLAGS) $(CPPFLAGS) $(INC_EIGEN) $(INC_GSL) -MMD -MP -c $< -o $@

$(TEST_SUPPORT)/valid%.so: tests/support/envelope_adapter.c tests/support/Makefile | $(TEST_SUPPORT)
	$(CC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared -DCHANNELS=$* $< -lm -o $@
$(TEST_SUPPORT)/nan.so: tests/support/envelope_adapter.c tests/support/Makefile | $(TEST_SUPPORT)
	$(CC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared -DNONFINITE_ENVELOPE $< -lm -o $@
$(TEST_SUPPORT)/missing.so: tests/support/envelope_adapter.c tests/support/Makefile | $(TEST_SUPPORT)
	$(CC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared -DOMIT_ENVELOPE $< -lm -o $@
$(TEST_SUPPORT)/rotors.so: tests/support/envelope_adapter.c tests/support/Makefile | $(TEST_SUPPORT)
	$(CC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared -DCHANNELS=5 -DQ_SIZE=7 $< -lm -o $@
$(TEST_SUPPORT)/lifecycle.so: tests/support/envelope_lifecycle.c tests/support/Makefile | $(TEST_SUPPORT)
	$(MPICC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared $< -lm -o $@
$(DIPOLE_HOOK_LIBS): $(TEST_SUPPORT)/dipole%.so: tests/support/dipole_adapter.c tests/support/Makefile | $(TEST_SUPPORT)
	$(MPICC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared -DDIPOLE_ID=$* $< -lm -o $@
$(TEST_SUPPORT)/dipole-free-only.so: tests/support/dipole_adapter.c tests/support/Makefile | $(TEST_SUPPORT)
	$(MPICC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared -DDIPOLE_ID=3 -DDIPOLE_NO_INIT $< -lm -o $@
$(TEST_SUPPORT)/dipole-pes5.so: tests/support/envelope_adapter.c tests/support/Makefile | $(TEST_SUPPORT)
	$(CC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared -DQ_SIZE=5 $< -lm -o $@
$(TEST_SUPPORT)/rotor-bath-projection.so: tests/support/rotor_bath_projection.c tests/support/Makefile | $(TEST_SUPPORT)
	$(MPICC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared $< -lm -o $@
$(TEST_SUPPORT)/correlation.so: tests/support/correlation_adapter.c tests/support/Makefile | $(TEST_SUPPORT)
	$(CC) $(FLAGS) $(CPPFLAGS) -std=c11 -fPIC -shared $< -lm -ldl -o $@

hawaii_test.exe: build/hawaii_test.o build/nmz_controls.o build/nmz_response.o $(REGRESSION_OBJECTS) $(H2AR_TEST_OBJECTS) $(H2AR_OBJ)/meyer.o \
    build/mini-md/test_linear_atoms.o $(MINI_MD_OBJECTS) $(DIPOLE_CORRELATION_OBJ) $(NMZ_PAIR_OBJ) $(FLUX_OBJECTS) \
    driver.exe $(TEST_SUPPORT)/nmz-failed-gradient.so build/perm_dipole_coar.so $(H2AR_CORRELATION_LIBS) $(H2AR_FLUX_LIBS) $(ENVELOPE_TEST_LIBS) $(DIPOLE_TEST_LIBS) $(TEST_SUPPORT)/correlation.so \
    $(TEST_SUPPORT)/rotor-bath-projection.so build/potv_coar_cached.so \
    examples/phase_space_integration_co2_ar.exe examples/trajectory_co2_ar.exe
	$(CXX) $(filter %.o,$^) $(LDFLAGS) $(LIBS) -ldl -o $@

$(TEST_SUPPORT)/gordon_scattering.o: CPPFLAGS += -Isrc

$(TEST_SUPPORT)/gordon_solver.o: tests/support/gordon_solver.c tests/support/Makefile | $(TEST_SUPPORT)
	$(CC) $(FLAGS) $(INC) -std=c11 -MMD -MP -c $< -o $@

$(TEST_SUPPORT)/flux_sampling.o: tests/support/flux_sampling.c tests/support/Makefile | $(TEST_SUPPORT)
	$(CC) $(FLAGS) $(INC) -std=c11 -MMD -MP -c $< -o $@

-include $(wildcard $(TEST_SUPPORT)/*.d)

build/nmz_controls.o: tests/nmz/test_nmz.c src/nmz.h | build
	$(CC) $(FLAGS) -std=c11 -Isrc -MMD -c $< -o $@

build/mini-md/test_linear_atoms.o: tests/mini-md/test_linear_atoms.c src/rotor_atom_orbits.h src/mini_md_bath.h src/mini_md_burn_in.h src/dipole_correlation.h | build/mini-md
	$(CC) $(FLAGS) $(INC) -std=c11 -MMD -MP -c $< -o $@

$(TEST_SUPPORT)/nmz-failed-gradient.so: tests/nmz/failed_gradient.c | $(TEST_SUPPORT)
	$(CC) $(FLAGS) -shared -fPIC $< -o $@
