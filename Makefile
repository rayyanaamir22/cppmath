# compiler
CXX = g++
CXXFLAGS = -std=c++17 -Iinclude -Iinclude/doctest/doctest $(EXTRA)
# Extra flags from the command line, e.g. make test BUILD=build-asan EXTRA="-fsanitize=address"
EXTRA =

# Tests and examples share object files: each source is compiled once, into $(BUILD)/<its path>.o, however many
# binaries link it. -MMD writes the headers each object used to a .d file next to it, so changing a header rebuilds
# what includes it. Rules list .cpp files inside $(call obj,...), which turns them into those objects.
BUILD = build
obj = $(patsubst %.cpp,$(BUILD)/%.o,$(1))

# Benchmark build flags (add AVX for SIMD on x86_64 only)
ARCH := $(shell uname -m)
ifeq ($(ARCH),x86_64)
    BENCH_CXXFLAGS = $(CXXFLAGS) -O3 -mavx
else
    BENCH_CXXFLAGS = $(CXXFLAGS) -O3
endif
BENCHMARKS := $(patsubst benchmarks/%.cpp,benchmarks/%,$(wildcard benchmarks/*/*.cpp))

# Define groups - manually list tests for now (can be automated later)
TESTS = test_matrix test_decomposition test_simd test_matmul test_lazy test_eigen test_matrix_functions test_multivariable test_taylor test_limit test_quadrature test_definite test_steps test_api test_graph test_root test_vector test_combo test_prime test_finite_field test_structures test_sets test_field_interpretation test_diff test_modular test_big_integer test_polynomial test_roots test_factor test_factor_rational test_field_polynomial test_quaternion test_group test_lie test_rotation test_solve test_guide test_match test_identities test_integrate test_ode test_diffeq test_stencil test_pde \
	test_signature test_expression test_traversal test_evaluate test_binders test_simplify test_setexpr test_parser test_syntax test_latex test_semantics test_linear test_category test_normal_form test_complex
# Source groups. core is linked as a whole: its pieces depend on each other (the
# printer behind Expression::toString, the Signature behind the builders, ...).
CORE_SRC = $(wildcard src/core/*.cpp) $(wildcard src/core/parse/*.cpp)
SETS_SRC = src/sets/IntervalSet.cpp src/sets/FiniteSet.cpp src/sets/UnionSet.cpp src/sets/IntersectionSet.cpp src/sets/EmptySet.cpp src/sets/UniversalSet.cpp src/sets/PredicateSet.cpp src/sets/normal_form.cpp
TESTS += test_subspaces
QUATERNION_SRC = src/abstract_algebra/quaternion/Quaternion.cpp
TESTS += test_abelian test_permutation test_field_extension
TESTS += test_galois
LIE_SRC = src/abstract_algebra/lie/Rotation.cpp src/abstract_algebra/lie/Heisenberg.cpp src/abstract_algebra/lie/DoubleCover.cpp $(QUATERNION_SRC) $(GEOMETRY_SRC)
GEOMETRY_SRC = src/geometry/rotation.cpp src/linalg/vector.cpp
ALGEBRA_SRC = src/algebra/polynomial.cpp src/algebra/roots.cpp src/algebra/expression.cpp src/algebra/factor_rational.cpp src/algebra/irreducible.cpp $(BIG_NUMBER_SRC)
NUMERICS_SRC = src/numerics/root.cpp src/numerics/expression.cpp src/calculus/diff.cpp
API_SRC = src/api/api.cpp src/api/json.cpp src/calculus/limit.cpp src/calculus/definite.cpp src/calculus/continuity.cpp src/numerics/root.cpp src/calculus/taylor.cpp src/numerics/quadrature.cpp $(DIFFEQ_SRC)
TESTS += test_line_integral test_continuity
DIFFEQ_SRC = src/diffeq/problem.cpp src/diffeq/solution.cpp src/diffeq/solve.cpp src/diffeq/existence.cpp src/calculus/continuity.cpp src/diffeq/pde.cpp src/diffeq/pde_solution.cpp src/diffeq/pde_solve.cpp src/diffeq/pde_exact.cpp src/numerics/stencil.cpp src/linalg/banded.cpp src/calculus/integrate.cpp src/numerics/ode.cpp src/linalg/vector.cpp $(SOLVE_SRC)
SOLVE_SRC = src/solve/problem.cpp src/solve/solution.cpp src/solve/solve.cpp src/solve/identities.cpp src/solve/rules.cpp $(NUMERICS_SRC) $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC)
NUMBER_THEORY_SRC = src/number_theory/prime.cpp src/number_theory/modular.cpp
BIG_NUMBER_SRC = src/number_theory/big_integer.cpp src/number_theory/big_rational.cpp src/number_theory/factorization.cpp $(NUMBER_THEORY_SRC)
TESTS += test_factorization

# Examples: examples/<module>/[<part>/]<name>.cpp builds ./example_<name>, so the binaries sort together.
EXAMPLES = example_field example_group example_lie example_ring example_adjoint example_rotation example_vector_space example_quaternion example_gimbal_lock example_core example_graph example_calculus example_matrix example_decomposition example_eigen example_ml_pipeline example_vector example_set example_solve example_ode example_pde
EXAMPLES += example_galois

TESTS += test_irreducible
TESTS += test_library

all: $(TESTS) $(EXAMPLES)

$(BUILD)/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -MMD -MP -c -o $@ $<

# The library, for use in other projects: every source, optimised, in $(BUILD)/libcppmath.a. Its objects are separate
# from the tests' unoptimised ones. For AVX on x86-64: make lib EXTRA="-mavx -mfma", and compile your code with the
# same flags, since some headers choose their SIMD type by them.
LIB = $(BUILD)/libcppmath.a
LIB_CXXFLAGS = -std=c++17 -Iinclude -O2 $(EXTRA)
LIB_OBJ = $(patsubst %.cpp,$(BUILD)/lib/%.o,$(shell find src -name '*.cpp' | sort))

lib: $(LIB)

# Archived from scratch, and with q rather than r, because different modules have files of the same name (solve.cpp).
$(LIB): $(LIB_OBJ)
	rm -f $@
	ar -qcs $@ $^

$(BUILD)/lib/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(LIB_CXXFLAGS) -MMD -MP -c -o $@ $<

test_library: $(call obj,tests/utils/test_library.cpp) $(LIB)
	$(CXX) $(CXXFLAGS) -pthread -o $@ $^

-include $(shell find $(BUILD) -name '*.d' 2>/dev/null)

example_solve: $(call obj,examples/solve/solve.cpp $(SOLVE_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_ode: $(call obj,examples/diffeq/ode.cpp $(DIFFEQ_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_pde: $(call obj,examples/diffeq/pde.cpp $(DIFFEQ_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_field: $(call obj,examples/abstract_algebra/field/field.cpp src/abstract_algebra/field/FiniteField.cpp src/abstract_algebra/field/NumberField.cpp src/abstract_algebra/field/GaloisField.cpp src/abstract_algebra/group/Permutation.cpp src/abstract_algebra/group/PermutationGroup.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_group: $(call obj,examples/abstract_algebra/group/group.cpp src/abstract_algebra/group/SymmetricGroup3.cpp src/abstract_algebra/group/Permutation.cpp src/abstract_algebra/group/PermutationGroup.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_adjoint: $(call obj,examples/abstract_algebra/lie/adjoint.cpp $(LIE_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_rotation: $(call obj,examples/abstract_algebra/lie/rotation.cpp $(LIE_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_lie: $(call obj,examples/abstract_algebra/lie/lie.cpp src/abstract_algebra/lie/Heisenberg.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_ring: $(call obj,examples/abstract_algebra/ring/ring.cpp src/abstract_algebra/ring/IntegerMod4.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_vector_space: $(call obj,examples/abstract_algebra/vector/vector_space.cpp src/abstract_algebra/vector/R2VectorSpace.cpp src/abstract_algebra/vector/NumericVectorSpace.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_quaternion: $(call obj,examples/abstract_algebra/quaternion/quaternion.cpp $(QUATERNION_SRC) src/linalg/vector.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_gimbal_lock: $(call obj,examples/abstract_algebra/quaternion/gimbal_lock.cpp $(QUATERNION_SRC) $(GEOMETRY_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_core: $(call obj,examples/core/core.cpp src/abstract_algebra/field/FiniteField.cpp src/abstract_algebra/field/FieldInterpretation.cpp src/calculus/diff.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_graph: $(call obj,examples/graph/graph.cpp src/graph/graph.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_matrix: $(call obj,examples/linalg/matrix.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_eigen: $(call obj,examples/linalg/eigen.cpp src/linalg/eigen.cpp src/linalg/matrix_functions.cpp src/linalg/matmul.cpp src/linalg/decomposition.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_calculus: $(call obj,examples/calculus/calculus.cpp src/calculus/multivariable.cpp src/calculus/taylor.cpp src/calculus/limit.cpp src/calculus/diff.cpp src/calculus/definite.cpp src/calculus/continuity.cpp src/numerics/root.cpp src/calculus/integrate.cpp src/numerics/quadrature.cpp src/linalg/decomposition.cpp src/linalg/vector.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_decomposition: $(call obj,examples/linalg/decomposition.cpp src/linalg/decomposition.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_ml_pipeline: $(call obj,examples/linalg/ml_pipeline.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_vector: $(call obj,examples/linalg/vector.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

example_set: $(call obj,examples/sets/set.cpp src/sets/IntervalSet.cpp src/sets/FiniteSet.cpp src/sets/UnionSet.cpp src/sets/IntersectionSet.cpp src/sets/EmptySet.cpp src/sets/UniversalSet.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test: $(TESTS)
	@# Every suite runs, and any failure fails the target (a plain loop would report only the last suite's).
	@failed=""; for t in $(TESTS); do ./$$t || failed="$$failed $$t"; done; \
	if [ -n "$$failed" ]; then echo "FAILED:$$failed"; exit 1; fi

# Doc comments that don't match the declaration under them (a @param that isn't a parameter), in every public header.
check-docs:
	@bad=$$(for h in $$(find include/cppmath -name '*.hpp'); do \
		clang++ $(CXXFLAGS) -Wdocumentation -fsyntax-only $$h 2>&1 | grep 'Wdocumentation'; done); \
	if [ -n "$$bad" ]; then echo "$$bad"; exit 1; fi; echo "doc comments match"

# Individual test rules
test_matrix: $(call obj,tests/linalg/test_matrix.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_matmul: $(call obj,tests/linalg/test_matmul.cpp src/linalg/matmul.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_lazy: $(call obj,tests/linalg/test_lazy.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_eigen: $(call obj,tests/linalg/test_eigen.cpp src/linalg/eigen.cpp src/linalg/decomposition.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_subspaces: $(call obj,tests/linalg/test_subspaces.cpp src/linalg/svd.cpp src/linalg/vector.cpp $(BIG_NUMBER_SRC) src/core/Rational.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_matrix_functions: $(call obj,tests/linalg/test_matrix_functions.cpp src/linalg/matrix_functions.cpp src/linalg/eigen.cpp src/linalg/matmul.cpp src/linalg/decomposition.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_multivariable: $(call obj,tests/calculus/test_multivariable.cpp src/calculus/multivariable.cpp src/calculus/diff.cpp src/linalg/vector.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_taylor: $(call obj,tests/calculus/test_taylor.cpp src/calculus/taylor.cpp src/calculus/diff.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_limit: $(call obj,tests/calculus/test_limit.cpp src/calculus/limit.cpp src/calculus/diff.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_quadrature: $(call obj,tests/numerics/test_quadrature.cpp src/numerics/quadrature.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_definite: $(call obj,tests/calculus/test_definite.cpp src/calculus/definite.cpp src/calculus/continuity.cpp src/numerics/root.cpp src/calculus/integrate.cpp src/calculus/limit.cpp src/calculus/diff.cpp src/numerics/quadrature.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

# The guide's line-integral snippets (an extra prerequisite line: make merges it into test_guide's rule).
test_guide: $(call obj,src/calculus/line_integral.cpp)

test_line_integral: $(call obj,tests/calculus/test_line_integral.cpp src/calculus/line_integral.cpp src/calculus/multivariable.cpp src/linalg/vector.cpp src/calculus/definite.cpp src/calculus/continuity.cpp src/numerics/root.cpp src/calculus/integrate.cpp src/calculus/limit.cpp src/calculus/diff.cpp src/numerics/quadrature.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_continuity: $(call obj,tests/calculus/test_continuity.cpp src/calculus/continuity.cpp src/numerics/root.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_steps: $(call obj,tests/core/test_steps.cpp src/calculus/limit.cpp src/calculus/definite.cpp src/calculus/continuity.cpp src/numerics/root.cpp src/numerics/quadrature.cpp $(DIFFEQ_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_api: $(call obj,tests/api/test_api.cpp $(API_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_simd: $(call obj,tests/utils/test_simd.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_decomposition: $(call obj,tests/linalg/test_decomposition.cpp src/linalg/decomposition.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_graph: $(call obj,tests/graph/test_graph.cpp src/graph/graph.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_stencil: $(call obj,tests/numerics/test_stencil.cpp src/numerics/stencil.cpp src/linalg/banded.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_ode: $(call obj,tests/numerics/test_ode.cpp src/numerics/ode.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_root: $(call obj,tests/numerics/test_root.cpp src/numerics/root.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_vector: $(call obj,tests/linalg/test_vector.cpp src/linalg/vector.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_combo: $(call obj,tests/combinatorics/test_combo.cpp src/combinatorics/combo.cpp $(NUMBER_THEORY_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_prime: $(call obj,tests/number_theory/test_prime.cpp $(NUMBER_THEORY_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_big_integer: $(call obj,tests/number_theory/test_big_integer.cpp $(BIG_NUMBER_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_factorization: $(call obj,tests/number_theory/test_factorization.cpp $(BIG_NUMBER_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_modular: $(call obj,tests/number_theory/test_modular.cpp $(NUMBER_THEORY_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_finite_field: $(call obj,tests/abstract_algebra/field/test_finite_field.cpp src/abstract_algebra/field/FiniteField.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_signature: $(call obj,tests/core/test_signature.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_field_interpretation: $(call obj,tests/abstract_algebra/field/test_field_interpretation.cpp src/abstract_algebra/field/FiniteField.cpp src/abstract_algebra/field/FieldInterpretation.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_structures: $(call obj,tests/abstract_algebra/test_structures.cpp src/abstract_algebra/field/FiniteField.cpp src/abstract_algebra/group/SymmetricGroup3.cpp src/abstract_algebra/lie/Heisenberg.cpp src/abstract_algebra/ring/IntegerMod4.cpp src/abstract_algebra/vector/R2VectorSpace.cpp src/abstract_algebra/vector/NumericVectorSpace.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_sets: $(call obj,tests/sets/test_sets.cpp $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_expression: $(call obj,tests/core/test_expression.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_traversal: $(call obj,tests/core/test_traversal.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_evaluate: $(call obj,tests/core/test_evaluate.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_binders: $(call obj,tests/core/test_binders.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_simplify: $(call obj,tests/core/test_simplify.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_complex: $(call obj,tests/core/test_complex.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_match: $(call obj,tests/core/test_match.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_diff: $(call obj,tests/calculus/test_diff.cpp src/calculus/diff.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_integrate: $(call obj,tests/calculus/test_integrate.cpp src/calculus/integrate.cpp src/calculus/diff.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_setexpr: $(call obj,tests/core/test_setexpr.cpp src/calculus/diff.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_quaternion: $(call obj,tests/abstract_algebra/test_quaternion.cpp $(QUATERNION_SRC) $(GEOMETRY_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_group: $(call obj,tests/abstract_algebra/test_group.cpp src/abstract_algebra/group/SymmetricGroup3.cpp $(LIE_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_permutation: $(call obj,tests/abstract_algebra/test_permutation.cpp src/abstract_algebra/group/Permutation.cpp src/abstract_algebra/group/PermutationGroup.cpp src/abstract_algebra/group/AbelianGroup.cpp $(QUATERNION_SRC) src/linalg/vector.cpp src/number_theory/big_integer.cpp $(NUMBER_THEORY_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_field_extension: $(call obj,tests/abstract_algebra/test_field_extension.cpp src/abstract_algebra/field/NumberField.cpp src/abstract_algebra/field/GaloisField.cpp src/abstract_algebra/field/FiniteField.cpp src/abstract_algebra/group/Permutation.cpp src/abstract_algebra/group/PermutationGroup.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

GALOIS_SRC = src/abstract_algebra/galois/GaloisGroup.cpp src/abstract_algebra/galois/SplittingAlgebra.cpp src/abstract_algebra/field/NumberField.cpp src/abstract_algebra/field/FiniteField.cpp src/abstract_algebra/group/Permutation.cpp src/abstract_algebra/group/PermutationGroup.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC)

test_galois: $(call obj,tests/abstract_algebra/test_galois.cpp $(GALOIS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

example_galois: $(call obj,examples/abstract_algebra/galois/galois.cpp $(GALOIS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_abelian: $(call obj,tests/abstract_algebra/test_abelian.cpp src/abstract_algebra/group/AbelianGroup.cpp $(QUATERNION_SRC) src/linalg/vector.cpp src/number_theory/big_integer.cpp $(NUMBER_THEORY_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_lie: $(call obj,tests/abstract_algebra/test_lie.cpp $(LIE_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_rotation: $(call obj,tests/geometry/test_rotation.cpp $(GEOMETRY_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_factor: $(call obj,tests/algebra/test_factor.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_factor_rational: $(call obj,tests/algebra/test_factor_rational.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_guide: $(call obj,tests/guide/test_guide.cpp $(DIFFEQ_SRC) src/calculus/multivariable.cpp src/calculus/taylor.cpp src/calculus/limit.cpp src/calculus/definite.cpp src/calculus/continuity.cpp src/numerics/root.cpp src/numerics/quadrature.cpp src/api/api.cpp src/api/json.cpp src/linalg/interpretation.cpp src/linalg/decomposition.cpp src/linalg/matrix_functions.cpp src/linalg/eigen.cpp src/linalg/matmul.cpp src/linalg/svd.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_solve: $(call obj,tests/solve/test_solve.cpp $(SOLVE_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_identities: $(call obj,tests/solve/test_identities.cpp $(SOLVE_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_diffeq: $(call obj,tests/diffeq/test_diffeq.cpp $(DIFFEQ_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_pde: $(call obj,tests/diffeq/test_pde.cpp $(DIFFEQ_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_roots: $(call obj,tests/algebra/test_roots.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_irreducible: $(call obj,tests/algebra/test_irreducible.cpp $(ALGEBRA_SRC) $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_field_polynomial: $(call obj,tests/abstract_algebra/field/test_field_polynomial.cpp src/abstract_algebra/field/FiniteField.cpp)
	$(CXX) $(CXXFLAGS) -o $@ $^

test_polynomial: $(call obj,tests/algebra/test_polynomial.cpp $(ALGEBRA_SRC) src/calculus/diff.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_latex: $(call obj,tests/core/test_latex.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_syntax: $(call obj,tests/core/test_syntax.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_semantics: $(call obj,tests/core/test_semantics.cpp src/calculus/diff.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_linear: $(call obj,tests/linalg/test_linear.cpp src/linalg/interpretation.cpp src/linalg/decomposition.cpp src/linalg/matrix_functions.cpp src/linalg/eigen.cpp src/linalg/matmul.cpp src/linalg/vector.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_category: $(call obj,tests/category/test_category.cpp src/category/syntactic.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_normal_form: $(call obj,tests/sets/test_normal_form.cpp $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

test_parser: $(call obj,tests/core/test_parser.cpp $(CORE_SRC) $(SETS_SRC))
	$(CXX) $(CXXFLAGS) -o $@ $^

clean:
	rm -f $(TESTS) $(EXAMPLES) $(BENCHMARKS)
	rm -rf $(BUILD)
	@# Also binaries this Makefile doesn't list: built on another branch, or under an old name (*_demo). Only
	@# executables are removed, so a source file that happens to match a pattern is safe.
	find . -maxdepth 1 -type f -perm -u+x \( -name 'test_*' -o -name 'example_*' -o -name '*_demo' -o -name 'ml_pipeline' \) -delete
	find benchmarks -type f -perm -u+x -name 'bench_*' ! -name '*.cpp' -delete

# Pattern rule for benchmarks (benchmarks/<subdir>/<file>.cpp -> benchmarks/<subdir>/<file>)
# Per-benchmark deps: add a rule below if a benchmark needs sources.
benchmarks/linalg/bench_vector_simd: benchmarks/linalg/bench_vector_simd.cpp src/linalg/vector.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/linalg/bench_decomposition: benchmarks/linalg/bench_decomposition.cpp src/linalg/decomposition.cpp src/linalg/eigen.cpp src/linalg/matrix_functions.cpp src/linalg/matmul.cpp src/linalg/vector.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/linalg/bench_lazy: benchmarks/linalg/bench_lazy.cpp src/linalg/vector.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/linalg/bench_matmul: benchmarks/linalg/bench_matmul.cpp src/linalg/matmul.cpp src/linalg/vector.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/numerics/bench_root_newton: benchmarks/numerics/bench_root_newton.cpp src/numerics/root.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/algebra/bench_polynomial: benchmarks/algebra/bench_polynomial.cpp src/algebra/polynomial.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/numerics/bench_stencil: benchmarks/numerics/bench_stencil.cpp src/numerics/stencil.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/numerics/bench_quadrature: benchmarks/numerics/bench_quadrature.cpp src/numerics/quadrature.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/numerics/bench_ode: benchmarks/numerics/bench_ode.cpp src/numerics/ode.cpp src/linalg/vector.cpp
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

benchmarks/solve/bench_identities: benchmarks/solve/bench_identities.cpp $(SOLVE_SRC)
	$(CXX) $(BENCH_CXXFLAGS) -o $@ $^

# Build all benchmarks
benchmarks: $(BENCHMARKS)

# Run all benchmarks
run-benchmarks: benchmarks
	@for bm in $(BENCHMARKS); do \
		echo "Running $$bm:"; \
		./$$bm; \
	echo "----------------------"; \
	done

# Usage:
#   make benchmarks        # Build all benchmarks in benchmarks/*/*.cpp
#   make run-benchmarks    # Build and run all benchmarks 