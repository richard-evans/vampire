#--------------------------------------------------------------
#          Makefile for main module
#--------------------------------------------------------------

# List module object filenames
main_objects =\
command.o \
githash.o \
initialise_variables.o \
main.o \
version.o

# Append module objects to global tree
OBJECTS+=$(addprefix obj/main/,$(main_objects))

# The commit hash is compiled into githash.cpp: rebuild it when the hash changes (GHASH_FILE, root makefile)
$(addprefix obj/main/,githash.o githash_par.o githash_gdb.o githash_gdb_par.o githash_llvm.o githash_llvm_par.o \
   githash_test.o githash_test_par.o githash_i.o githash_i_par.o githash_archer_par.o) : $(GHASH_FILE)

# Add specific options for every compiler (ugh)
# GNU
obj/main/githash.o : OPTIONS = -DGHASH='$(GHASH)'
obj/main/githash_par.o : OPTIONS = -DGHASH='$(GHASH)'
# GNU DEBUG
obj/main/githash_gdb.o : OPTIONS = -DGHASH='$(GHASH)'
obj/main/githash_gdb_par.o : OPTIONS = -DGHASH='$(GHASH)'
# LLVM
obj/main/githash_llvm.o : OPTIONS = -DGHASH='$(GHASH)'
obj/main/githash_llvm_par.o : OPTIONS = -DGHASH='$(GHASH)'
# TEST SUITE
obj/main/githash_test.o : OPTIONS = -DGHASH='$(GHASH)'
obj/main/githash_test_par.o : OPTIONS = -DGHASH='$(GHASH)'
# INTEL
obj/main/githash_i.o : OPTIONS = -DGHASH='$(GHASH)'
obj/main/githash_i_par.o : OPTIONS = -DGHASH='$(GHASH)'
# ARCHER
obj/main/githash_archer_par.o : OPTIONS = -DGHASH='$(GHASH)'
