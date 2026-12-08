# KinFit QA test suite (CTest).
#
#   cmake -S . -B build            # tests are on by default (KINFIT_BUILD_TESTS)
#   cmake --build build
#   ctest --test-dir build --output-on-failure
#
# Every test case is its own CTest entry: <executable>.<case>.
# Cases listed under DISABLED encode the *correct* behaviour of a known bug;
# CTest reports them as "Not Run (Disabled)". Remove a case from DISABLED once
# the bug is fixed (see TODO.md).

# kinfit_add_test(<exe> CASES <case>... [DISABLED <case>...] [LABELS <l>...])
function(kinfit_add_test exe)
  cmake_parse_arguments(T "" "" "CASES;DISABLED;LABELS" ${ARGN})
  add_executable(${exe} ${exe}.cxx)
  target_link_libraries(${exe} PRIVATE KinFit)
  target_include_directories(${exe} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  foreach(case ${T_CASES} ${T_DISABLED})
    add_test(NAME ${exe}.${case} COMMAND ${exe} ${case}
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(${exe}.${case} PROPERTIES LABELS "${T_LABELS}")
  endforeach()
  foreach(case ${T_DISABLED})
    set_tests_properties(${exe}.${case} PROPERTIES DISABLED TRUE)
  endforeach()
endfunction()

kinfit_add_test(test_particle
  LABELS core io
  CASES construct_from_R_Z construct_from_point_gives_PCA sign_of_R
        covariance_5x5 covariance_wrong_size_ignored io_roundtrip_tclonesarray
        construct_from_point_has_5x5_covariance construct_from_point_along_z neutral_hit setters_store_values)

kinfit_add_test(test_field
  LABELS core field
  CASES uniform by_of_z_histogram by_of_xz_histogram function
        grid_interpolation grid_mirror_symmetries)

kinfit_add_test(test_trajectory
  LABELS core field
  CASES radius_and_turning_direction straight_lines helix_equals_runge_kutta
        closest_approach track_parameter_round_trip
        track_parameters_match_toy_helix closest_approach_jacobian
        track_state_z_conversion)

kinfit_add_test(test_vertexfinder
  LABELS core vertex
  CASES lines_exact_intersection lines_parallel_tracks_fail_cleanly
        lines_nearly_parallel_fail_cleanly finders_ignore_neutral_hits
        field_finder_exact_vertex field_finder_estimate_without_convergence
        helix_exact_vertex helix_low_pt_loopers helix_negative_field
        helix_zero_field_equals_lines helix_neutral_tracks_are_lines
        helix_wrong_field_sign helix_parallel_tracks_fail_cleanly)

kinfit_add_test(test_kinfitter
  LABELS core fitter
  CASES exact_4C exact_Mass exact_Vertex exact_MassVtx exact_MissingParticle
        exact_3C
        pulls_4C pulls_Mass pulls_Vertex pulls_MissingParticle pulls_3C
        jacobian_4C jacobian_Mass jacobian_Vertex jacobian_MissingParticle
        jacobian_3C
        pull_of_unconstrained_parameter mass_exclusive_candidates
        missing_particle_single_track missing_particle_covariance
        near_singular_system_fails angles_normalised_near_pi
        single_iteration_returns_true
        exact_MissingMass pulls_MissingMass jacobian_MissingMass
        pulls_MassVtx jacobian_MassVtx converges_with_zero_parameters
        jacobian_Mass_three_particles two_mass_constraints_on_subsets
        vertex_plus_mass invalid_configuration_returns_false ndf_per_constraint
        covariance_symmetric_and_refit_stable)

kinfit_add_test(test_vertexfit
  LABELS core fitter vertex field
  CASES exact_B0 exact_Bz exact_By exact_ByZ exact_ByXZ exact_function
        pulls_B0 pulls_Bz pulls_By pulls_ByZ pulls_ByXZ pulls_function
        jacobian_B0 jacobian_Bz jacobian_ByZ jacobian_function
        neutral_4C_vertex_Bz neutral_4C_vertex_ByZ jacobian_neutral_4C_vertex
        neutral_mass_fixed_origin legacy_vertex_uses_all_tracks
        lambda_mass_vertex_ByZ)

kinfit_add_test(test_decaycandfinder
  LABELS core vertex
  CASES momentum_from_daughter_energies direction_from_vertices
        covariance_accessors_agree covariance_symmetric_positive
        usable_as_3C_mother R_Z_of_flight_line
        covariance_matches_vertex_smearing degenerate_geometry_finite)

kinfit_add_test(test_coordinateconversion
  LABELS core
  CASES sph_to_cart cart_to_sph_forward cart_to_sph_backward
        errors_sph_to_cart errors_along_z_finite)

kinfit_add_test(test_analyzer
  LABELS analysis io
  CASES builder_selects_true_combination builder_no_double_use
        builder_unknown_task_no_abort
        analyzer_mass_fit_output analyzer_event_limit
        analyzer_processes_first_event builder_4C_plus_vertex_in_field
        analyzer_vertex_in_field)

# The self-contained examples double as smoke tests.
if(KINFIT_BUILD_EXAMPLES)
  add_test(NAME example.toy_lambda_fit COMMAND toy_lambda_fit 200)
  add_test(NAME example.vertex_constB COMMAND vertex_constB 3)
  add_test(NAME example.vertex_field_fit COMMAND vertex_field_fit 50)
  set_tests_properties(example.toy_lambda_fit example.vertex_constB
                       example.vertex_field_fit
                       PROPERTIES LABELS example)
endif()
