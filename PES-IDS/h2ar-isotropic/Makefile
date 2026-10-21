# Included by the repository Makefile. Model definitions stay beside the model;
# all rules use the same compiler/library configuration as the generic driver.
H2AR_SRC := PES-IDS/h2ar-isotropic
H2AR_BUILD := build/h2ar-isotropic
H2AR_OBJ := $(H2AR_BUILD)/objects
H2AR_INC := -I$(H2AR_SRC) -IPES-IDS -Isrc $(INC_EIGEN) $(INC_GSL)
H2AR_MAKEFILES := Makefile $(wildcard Makefile.config) $(H2AR_SRC)/Makefile
H2AR_COMPONENTS := 01 21 23 45
H2AR_INDEX_01 := 0
H2AR_INDEX_21 := 1
H2AR_INDEX_23 := 2
H2AR_INDEX_45 := 3
H2AR_OBSERVABLE_OBJECTS := $(addprefix $(H2AR_OBJ)/observable_,$(addsuffix .o,$(H2AR_COMPONENTS)))
H2AR_DIPOLE_OBJECTS := $(addprefix $(H2AR_OBJ)/dipole_,$(addsuffix .o,0 1 2 3 4))
H2AR_CORRELATION_LIBS := $(addprefix $(H2AR_BUILD)/observable_,$(addsuffix .so,$(H2AR_COMPONENTS))) $(H2AR_BUILD)/h2ar23_observable.so
H2AR_ENVELOPE_LIBS := $(addprefix $(H2AR_BUILD)/envelope_,$(addsuffix .so,$(H2AR_COMPONENTS)))
H2AR_ENVELOPE_OBJECTS := $(addprefix $(H2AR_OBJ)/envelope_,$(addsuffix .o,$(H2AR_COMPONENTS)))
H2AR_PRMU_LIBS := $(H2AR_BUILD)/hawaii_pes.so $(H2AR_BUILD)/envelope_pes.so \
    $(addprefix $(H2AR_BUILD)/hawaii_dipole_,$(addsuffix .so,0 1 2 3 4)) \
    $(H2AR_ENVELOPE_LIBS)
H2AR_TEST_OBJECTS := $(addprefix $(H2AR_OBJ)/test_,$(addsuffix .o,hawaii envelope components envelope_abi))

.PHONY: h2ar-isotropic h2ar-isotropic-correlation h2ar-isotropic-prmu
h2ar-isotropic: h2ar-isotropic-correlation h2ar-isotropic-prmu
h2ar-isotropic-correlation: $(H2AR_CORRELATION_LIBS)
h2ar-isotropic-prmu: $(H2AR_PRMU_LIBS)

$(H2AR_OBJ):
	mkdir -p $@

$(H2AR_OBJ)/leroy.o: PES-IDS/ai_pes_h2ar_leroy.c $(H2AR_MAKEFILES) | $(H2AR_OBJ)
	$(CC) -std=c11 $(FLAGS) $(CPPFLAGS) $(H2AR_INC) -fPIC -MMD -MP -c $< -o $@
$(H2AR_OBJ)/meyer.o: $(H2AR_SRC)/vendor/ai_ids_h2ar_meyer.cpp $(H2AR_MAKEFILES) | $(H2AR_OBJ)
	$(CXX) -std=c++17 $(FLAGS_EIGEN) $(CPPFLAGS) $(H2AR_INC) -fPIC -MMD -MP -c $< -o $@

$(H2AR_OBSERVABLE_OBJECTS): $(H2AR_OBJ)/observable_%.o: $(H2AR_SRC)/correlation/observable.c $(H2AR_MAKEFILES) | $(H2AR_OBJ)
	$(CC) -std=c11 $(FLAGS) $(CPPFLAGS) $(H2AR_INC) -DCOMPONENT_INDEX=$(H2AR_INDEX_$*) -fPIC -MMD -MP -c $< -o $@
$(H2AR_BUILD)/observable_%.so: $(H2AR_OBJ)/observable_%.o $(H2AR_OBJ)/leroy.o $(H2AR_MAKEFILES)
	$(CC) -shared $(filter %.o,$^) $(LDFLAGS) -lm -o $@
$(H2AR_OBJ)/observable23.o: $(H2AR_SRC)/correlation/observable23.c $(H2AR_MAKEFILES) | $(H2AR_OBJ)
	$(CC) -std=c11 $(FLAGS) $(CPPFLAGS) $(H2AR_INC) -fPIC -MMD -MP -c $< -o $@
$(H2AR_BUILD)/h2ar23_observable.so: $(H2AR_OBJ)/observable23.o $(H2AR_OBJ)/leroy.o $(H2AR_MAKEFILES)
	$(CC) -shared $(filter %.o,$^) $(LDFLAGS) -lm -o $@

$(H2AR_OBJ)/hawaii_pes.o $(H2AR_OBJ)/envelope_pes.o: $(H2AR_OBJ)/%_pes.o: $(H2AR_SRC)/%_pes.c $(H2AR_MAKEFILES) | $(H2AR_OBJ)
	$(CC) -std=c11 $(FLAGS) $(CPPFLAGS) $(H2AR_INC) -fPIC -MMD -MP -c $< -o $@
$(H2AR_BUILD)/%_pes.so: $(H2AR_OBJ)/%_pes.o $(H2AR_OBJ)/leroy.o $(H2AR_MAKEFILES)
	$(CC) -shared $(filter %.o,$^) $(LDFLAGS) -lm -o $@

$(H2AR_DIPOLE_OBJECTS): $(H2AR_OBJ)/dipole_%.o: $(H2AR_SRC)/hawaii_dipole.cpp $(H2AR_MAKEFILES) | $(H2AR_OBJ)
	$(CXX) -std=c++17 $(FLAGS_EIGEN) $(CPPFLAGS) $(H2AR_INC) -DCOMPONENT=$* -fPIC -MMD -MP -c $< -o $@
$(H2AR_BUILD)/hawaii_dipole_%.so: $(H2AR_OBJ)/dipole_%.o $(H2AR_OBJ)/meyer.o $(H2AR_MAKEFILES)
	$(CXX) -shared $(filter %.o,$^) $(LDFLAGS) $(LIB_GSL) -lm -o $@
$(H2AR_ENVELOPE_OBJECTS): $(H2AR_OBJ)/envelope_%.o: $(H2AR_SRC)/envelope.c $(H2AR_MAKEFILES) | $(H2AR_OBJ)
	$(CC) -std=c11 $(FLAGS) $(CPPFLAGS) $(H2AR_INC) -DCOMPONENT_INDEX=$(H2AR_INDEX_$*) -fPIC -MMD -MP -c $< -o $@
$(H2AR_ENVELOPE_LIBS): $(H2AR_BUILD)/envelope_%.so: $(H2AR_OBJ)/envelope_%.o $(H2AR_MAKEFILES)
	$(CC) -shared $(filter %.o,$^) $(LDFLAGS) $(LIB_GSL) -lm -o $@

$(H2AR_OBJ)/test_%.o: $(H2AR_SRC)/tests/test_h2ar_%.cpp $(H2AR_MAKEFILES) | $(H2AR_OBJ)
	$(CXX) -std=c++17 $(FLAGS_EIGEN) $(CPPFLAGS) $(H2AR_INC) -MMD -MP -MF $(@:.o=.d) -MT $@ -c $< -o $@

examples/h2ar_phase_%.exe: examples/h2ar_phase_%.c $(MPI_OBJ) build/loess.o $(H2AR_OBJ)/leroy.o $(H2AR_MAKEFILES)
	$(MPICC) $(FLAGS) $(CPPFLAGS) $(INC) -I$(H2AR_SRC) -MMD -MP -MF $(H2AR_OBJ)/phase_$*.d -MT $@ $< $(filter %.o,$^) $(LDFLAGS) -lm $(LIB_GSL) $(LIB_SUNDIALS) -lstdc++ -ldl -lpthread -o $@

# Compiler-generated dependencies cover model and example headers.
-include $(wildcard $(H2AR_OBJ)/*.d)
