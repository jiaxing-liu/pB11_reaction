cmake_minimum_required(VERSION 3.16)

project(pb11_reaction VERSION 1.0.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

option(PB11_BUILD_FORTRAN
       "Build the ISO_C_BINDING Fortran module when a compiler is available"
       ON)

set(PB11_FORTRAN_AVAILABLE OFF)
if(PB11_BUILD_FORTRAN)
    include(CheckLanguage)
    check_language(Fortran)
    if(CMAKE_Fortran_COMPILER)
        enable_language(Fortran)
        set(PB11_FORTRAN_AVAILABLE ON)
    else()
        message(WARNING
                "Fortran compiler not found; pb11_fortran target and its test "
                "will be disabled")
    endif()
endif()

if(POLICY CMP0167)
    cmake_policy(SET CMP0167 NEW)
endif()
find_package(Boost 1.70 REQUIRED)
find_package(Threads REQUIRED)

add_library(pb11 src/fusion_table_digest.cpp src/pb11.cpp src/pb11_c.cpp src/pb11_source.cpp
                   src/fusion_network.cpp src/fusion_rates.cpp
                   src/fusion_cross_sections.cpp src/fusion_kinetics.cpp src/fusion_radial_transport.cpp src/fusion_energy_work.cpp src/fusion_kinetic_geometry.cpp
                   src/fusion_coulomb.cpp src/fusion_beam.cpp src/fusion_rate_model.cpp
                   src/fusion_products.cpp src/fusion_laboratory.cpp
                   src/fusion_nuclear_coulomb.cpp
                   src/fusion_alpha_amplitudes.cpp
                   src/fusion_alpha_spectrum.cpp src/fusion_alpha_events.cpp src/fusion_thermal_birth.cpp src/fusion_birth_table.cpp src/fusion_beam_birth_table.cpp src/fusion_coupled_thermal.cpp src/fusion_pb_birth.cpp src/fusion_pb_population.cpp src/fusion_pb_source_bridge.cpp src/fusion_pb_lab_source_bridge.cpp src/fusion_reaction_event.cpp
                   src/fusion_target_burn.cpp src/fusion_target_network.cpp
                   src/fusion_transfer_rate.cpp src/fusion_two_component.cpp
                   src/fusion_birth_floor.cpp src/fusion_handoff.cpp src/fusion_thermal_burn.cpp src/fusion_nuclear_data.cpp src/fusion_source_state.cpp src/fusion_fast_moments.cpp src/fusion_flux_field.cpp src/fusion_flux_core.cpp src/fusion_flux_inverse.cpp src/fusion_flux_boundary.cpp src/fusion_magnetic_push.cpp src/fusion_boundary_segment.cpp src/fusion_prompt_orbit.cpp src/fusion_prompt_reduce.cpp src/fusion_thermal_markers.cpp)
add_library(pb11::pb11 ALIAS pb11)
target_link_libraries(pb11 PUBLIC Threads::Threads)
include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/BeamCacheIdentity.cmake")
pb11_add_beam_cache_kernel_identity(pb11 "${CMAKE_CURRENT_SOURCE_DIR}")

target_compile_features(pb11 PUBLIC cxx_std_17)
target_include_directories(
    pb11
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    PRIVATE
        ${Boost_INCLUDE_DIRS}
)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(pb11 PRIVATE -Wall -Wextra -Wpedantic)
    # A Fortran executable that consumes the static C++ library is linked by
    # the Fortran driver, which does not add the C++ runtime automatically.
    # Propagate it only for Fortran final links; C++ consumers keep their
    # normal driver behavior.
    target_link_libraries(pb11 INTERFACE
        "$<$<LINK_LANGUAGE:Fortran>:stdc++>"
    )
elseif(MSVC)
    target_compile_options(pb11 PRIVATE /W4)
endif()

add_executable(benchmark_pb11 examples/benchmark_pb11.cpp)
target_link_libraries(benchmark_pb11 PRIVATE pb11::pb11)
add_executable(thermal_network examples/thermal_network.cpp)
target_link_libraries(thermal_network PRIVATE pb11::pb11)

if(PB11_FORTRAN_AVAILABLE)
    add_library(pb11_fortran STATIC fortran/pb11_fortran.f90)
    add_library(pb11::fortran ALIAS pb11_fortran)
    set_target_properties(
        pb11_fortran
        PROPERTIES
            Fortran_MODULE_DIRECTORY
                "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
            EXPORT_NAME fortran
    )
    target_include_directories(
        pb11_fortran
        INTERFACE
            "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
            "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>"
    )
    target_link_libraries(pb11_fortran PUBLIC pb11::pb11)

    add_library(fusion_fortran STATIC fortran/fusion_fortran.f90)
    add_library(pb11::fusion_fortran ALIAS fusion_fortran)
    set_target_properties(
        fusion_fortran
        PROPERTIES
            Fortran_MODULE_DIRECTORY
                "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
            EXPORT_NAME fusion_fortran
    )
    target_include_directories(
        fusion_fortran
        INTERFACE
            "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
            "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>"
    )
    target_link_libraries(fusion_fortran PUBLIC pb11::pb11)

    add_library(fusion_kinetics_fortran STATIC
                fortran/fusion_kinetics_fortran.f90)
    add_library(pb11::fusion_kinetics_fortran ALIAS fusion_kinetics_fortran)
    set_target_properties(
        fusion_kinetics_fortran
        PROPERTIES
            Fortran_MODULE_DIRECTORY
                "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
            EXPORT_NAME fusion_kinetics_fortran
    )
    target_include_directories(
        fusion_kinetics_fortran
        INTERFACE
            "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
            "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>"
    )
    target_link_libraries(fusion_kinetics_fortran PUBLIC pb11::pb11)

    add_library(fusion_energy_work_fortran STATIC fortran/fusion_energy_work_fortran.f90)
    add_library(pb11::fusion_energy_work_fortran ALIAS fusion_energy_work_fortran)
    set_target_properties(fusion_energy_work_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_energy_work_fortran)
    target_include_directories(fusion_energy_work_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_energy_work_fortran PUBLIC pb11::pb11)

    add_library(fusion_radial_transport_fortran STATIC
                fortran/fusion_radial_transport_fortran.f90)
    add_library(pb11::fusion_radial_transport_fortran ALIAS fusion_radial_transport_fortran)
    set_target_properties(fusion_radial_transport_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_radial_transport_fortran)
    target_include_directories(fusion_radial_transport_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_radial_transport_fortran PUBLIC pb11::pb11)

    add_library(fusion_two_component_fortran STATIC
                fortran/fusion_two_component_fortran.f90)
    add_library(pb11::fusion_two_component_fortran ALIAS fusion_two_component_fortran)
    set_target_properties(fusion_two_component_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_two_component_fortran)
    target_include_directories(fusion_two_component_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_two_component_fortran PUBLIC
        pb11::pb11 fusion_kinetics_fortran)

    add_library(fusion_handoff_fortran STATIC fortran/fusion_handoff_fortran.f90)
    add_library(pb11::fusion_handoff_fortran ALIAS fusion_handoff_fortran)
    set_target_properties(fusion_handoff_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_handoff_fortran)
    target_include_directories(fusion_handoff_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_handoff_fortran PUBLIC pb11::pb11)

    add_library(fusion_birth_floor_fortran STATIC fortran/fusion_birth_floor_fortran.f90)
    add_library(pb11::fusion_birth_floor_fortran ALIAS fusion_birth_floor_fortran)
    set_target_properties(fusion_birth_floor_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_birth_floor_fortran)
    target_include_directories(fusion_birth_floor_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_birth_floor_fortran PUBLIC pb11::pb11)

    add_library(fusion_birth_table_fortran STATIC fortran/fusion_birth_table_fortran.f90)
    add_library(pb11::fusion_birth_table_fortran ALIAS fusion_birth_table_fortran)
    set_target_properties(fusion_birth_table_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_birth_table_fortran)
    target_include_directories(fusion_birth_table_fortran INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>)
    target_link_libraries(fusion_birth_table_fortran PUBLIC pb11::pb11 fusion_thermal_birth_fortran)

    add_library(fusion_birth_table_budget_fortran STATIC fortran/fusion_birth_table_budget_fortran.f90)
    add_library(pb11::fusion_birth_table_budget_fortran ALIAS fusion_birth_table_budget_fortran)
    set_target_properties(fusion_birth_table_budget_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_birth_table_budget_fortran)
    target_include_directories(fusion_birth_table_budget_fortran INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>)
    target_link_libraries(fusion_birth_table_budget_fortran PUBLIC pb11::fusion_birth_table_fortran pb11::fusion_thermal_birth_budget_fortran)

    add_library(fusion_coupled_thermal_fortran STATIC fortran/fusion_coupled_thermal_fortran.f90)
    add_library(pb11::fusion_coupled_thermal_fortran ALIAS fusion_coupled_thermal_fortran)
    set_target_properties(fusion_coupled_thermal_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_coupled_thermal_fortran)
    target_include_directories(fusion_coupled_thermal_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_coupled_thermal_fortran PUBLIC pb11::pb11 fusion_thermal_birth_fortran fusion_source_state_fortran)

    add_library(fusion_coupled_fast_fortran STATIC fortran/fusion_coupled_fast_fortran.f90)
    add_library(pb11::fusion_coupled_fast_fortran ALIAS fusion_coupled_fast_fortran)
    set_target_properties(fusion_coupled_fast_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_coupled_fast_fortran)
    target_include_directories(fusion_coupled_fast_fortran INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>)
    target_link_libraries(fusion_coupled_fast_fortran PUBLIC pb11::pb11 fusion_coupled_thermal_fortran)

    add_library(fusion_coupled_sources_floor_fortran STATIC fortran/fusion_coupled_sources_floor_fortran.f90)
    add_library(pb11::fusion_coupled_sources_floor_fortran ALIAS fusion_coupled_sources_floor_fortran)
    set_target_properties(fusion_coupled_sources_floor_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_coupled_sources_floor_fortran)
    target_include_directories(fusion_coupled_sources_floor_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_coupled_sources_floor_fortran PUBLIC
        pb11::fusion_coupled_sources_fortran pb11::fusion_birth_floor_fortran)

    add_library(fusion_coupled_sources_fortran STATIC fortran/fusion_coupled_sources_fortran.f90)
    add_library(pb11::fusion_coupled_sources_fortran ALIAS fusion_coupled_sources_fortran)
    set_target_properties(fusion_coupled_sources_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_coupled_sources_fortran)
    target_include_directories(fusion_coupled_sources_fortran INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>)
    target_link_libraries(fusion_coupled_sources_fortran PUBLIC pb11::pb11 fusion_coupled_fast_fortran)

    add_library(fusion_coupled_sources_budget_fortran STATIC fortran/fusion_coupled_sources_budget_fortran.f90)
    add_library(pb11::fusion_coupled_sources_budget_fortran ALIAS fusion_coupled_sources_budget_fortran)
    set_target_properties(fusion_coupled_sources_budget_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_coupled_sources_budget_fortran)
    target_include_directories(fusion_coupled_sources_budget_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_coupled_sources_budget_fortran PUBLIC
        pb11::fusion_coupled_sources_floor_fortran pb11::fusion_birth_table_budget_fortran)

    add_library(fusion_target_network_fortran STATIC fortran/fusion_target_network_fortran.f90)
    add_library(pb11::fusion_target_network_fortran ALIAS fusion_target_network_fortran)
    set_target_properties(fusion_target_network_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_target_network_fortran)
    target_include_directories(fusion_target_network_fortran INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>)
    target_link_libraries(fusion_target_network_fortran PUBLIC pb11::pb11)

    add_library(fusion_beam_birth_fortran STATIC fortran/fusion_beam_birth_fortran.f90)
    add_library(pb11::fusion_beam_birth_fortran ALIAS fusion_beam_birth_fortran)
    set_target_properties(fusion_beam_birth_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_beam_birth_fortran)
    target_include_directories(fusion_beam_birth_fortran INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>)
    target_link_libraries(fusion_beam_birth_fortran PUBLIC pb11::pb11 fusion_thermal_birth_fortran)

    add_library(fusion_beam_birth_table_fortran STATIC fortran/fusion_beam_birth_table_fortran.f90)
    add_library(pb11::fusion_beam_birth_table_fortran ALIAS fusion_beam_birth_table_fortran)
    set_target_properties(fusion_beam_birth_table_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_beam_birth_table_fortran)
    target_include_directories(fusion_beam_birth_table_fortran INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>)
    target_link_libraries(fusion_beam_birth_table_fortran PUBLIC pb11::pb11 fusion_birth_table_fortran fusion_beam_birth_fortran)

    add_library(fusion_thermal_birth_fortran STATIC fortran/fusion_thermal_birth_fortran.f90)
    add_library(pb11::fusion_thermal_birth_fortran ALIAS fusion_thermal_birth_fortran)
    set_target_properties(fusion_thermal_birth_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_thermal_birth_fortran)
    target_include_directories(fusion_thermal_birth_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_thermal_birth_fortran PUBLIC pb11::pb11 pb11::fortran)

    add_library(fusion_thermal_birth_budget_fortran STATIC fortran/fusion_thermal_birth_budget_fortran.f90)
    add_library(pb11::fusion_thermal_birth_budget_fortran ALIAS fusion_thermal_birth_budget_fortran)
    set_target_properties(fusion_thermal_birth_budget_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_thermal_birth_budget_fortran)
    target_include_directories(fusion_thermal_birth_budget_fortran INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>)
    target_link_libraries(fusion_thermal_birth_budget_fortran PUBLIC pb11::fusion_thermal_birth_fortran)

    add_library(fusion_reaction_event_fortran STATIC fortran/fusion_reaction_event_fortran.f90)
    add_library(pb11::fusion_reaction_event_fortran ALIAS fusion_reaction_event_fortran)
    set_target_properties(fusion_reaction_event_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_reaction_event_fortran)
    target_include_directories(fusion_reaction_event_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_reaction_event_fortran PUBLIC pb11::pb11 fusion_laboratory_fortran)

    add_library(fusion_pb_population_fortran STATIC fortran/fusion_pb_population_fortran.f90)
    add_library(pb11::fusion_pb_population_fortran ALIAS fusion_pb_population_fortran)
    set_target_properties(fusion_pb_population_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_pb_population_fortran)
    target_include_directories(fusion_pb_population_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_pb_population_fortran PUBLIC pb11::pb11 fusion_beam_fortran)

    add_library(fusion_pb_birth_fortran STATIC fortran/fusion_pb_birth_fortran.f90)
    add_library(pb11::fusion_pb_birth_fortran ALIAS fusion_pb_birth_fortran)
    set_target_properties(fusion_pb_birth_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_pb_birth_fortran)
    target_include_directories(fusion_pb_birth_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_pb_birth_fortran PUBLIC pb11::pb11)

    add_library(fusion_pb_source_bridge_fortran STATIC
                fortran/fusion_pb_source_bridge_fortran.f90)
    add_library(pb11::fusion_pb_source_bridge_fortran ALIAS
                fusion_pb_source_bridge_fortran)
    set_target_properties(fusion_pb_source_bridge_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_pb_source_bridge_fortran)
    target_include_directories(fusion_pb_source_bridge_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_pb_source_bridge_fortran PUBLIC
        pb11::pb11 fusion_pb_birth_fortran)

    add_library(fusion_pb_lab_source_bridge_fortran STATIC
                fortran/fusion_pb_lab_source_bridge_fortran.f90)
    add_library(pb11::fusion_pb_lab_source_bridge_fortran ALIAS
                fusion_pb_lab_source_bridge_fortran)
    set_target_properties(fusion_pb_lab_source_bridge_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_pb_lab_source_bridge_fortran)
    target_include_directories(fusion_pb_lab_source_bridge_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_pb_lab_source_bridge_fortran PUBLIC
        pb11::pb11 fusion_products_fortran)

    add_library(fusion_fsci_fortran STATIC fortran/fusion_fsci_fortran.f90)
    add_library(pb11::fusion_fsci_fortran ALIAS fusion_fsci_fortran)
    set_target_properties(fusion_fsci_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_fsci_fortran)
    target_include_directories(fusion_fsci_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_fsci_fortran PUBLIC pb11::pb11 fusion_spectrum_fortran)

    add_library(fusion_fast_moments_fortran STATIC fortran/fusion_fast_moments_fortran.f90)
    add_library(pb11::fusion_fast_moments_fortran ALIAS fusion_fast_moments_fortran)
    set_target_properties(fusion_fast_moments_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_fast_moments_fortran)
    target_include_directories(fusion_fast_moments_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_fast_moments_fortran PUBLIC pb11::pb11)

    add_library(fusion_source_state_fortran STATIC fortran/fusion_source_state_fortran.f90)
    add_library(pb11::fusion_source_state_fortran ALIAS fusion_source_state_fortran)
    set_target_properties(fusion_source_state_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_source_state_fortran)
    target_include_directories(fusion_source_state_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_source_state_fortran PUBLIC pb11::pb11)

    add_library(fusion_source_state_numerical_fortran STATIC fortran/fusion_source_state_numerical_fortran.f90)
    add_library(pb11::fusion_source_state_numerical_fortran ALIAS fusion_source_state_numerical_fortran)
    set_target_properties(fusion_source_state_numerical_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_source_state_numerical_fortran)
    target_include_directories(fusion_source_state_numerical_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_source_state_numerical_fortran PUBLIC pb11::fusion_source_volume_fortran)

    add_library(fusion_source_volume_fortran STATIC fortran/fusion_source_volume_fortran.f90)
    add_library(pb11::fusion_source_volume_fortran ALIAS fusion_source_volume_fortran)
    set_target_properties(fusion_source_volume_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_source_volume_fortran)
    target_include_directories(fusion_source_volume_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_source_volume_fortran PUBLIC pb11::pb11 fusion_source_state_fortran)

    add_library(fusion_kinetic_geometry_fortran STATIC fortran/fusion_kinetic_geometry_fortran.f90)
    add_library(pb11::fusion_kinetic_geometry_fortran ALIAS fusion_kinetic_geometry_fortran)
    set_target_properties(fusion_kinetic_geometry_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_kinetic_geometry_fortran)
    target_include_directories(fusion_kinetic_geometry_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_kinetic_geometry_fortran PUBLIC pb11::pb11 fusion_source_volume_fortran)

    add_library(fusion_nuclear_data_fortran STATIC fortran/fusion_nuclear_data_fortran.f90)
    add_library(pb11::fusion_nuclear_data_fortran ALIAS fusion_nuclear_data_fortran)
    set_target_properties(fusion_nuclear_data_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_nuclear_data_fortran)
    target_include_directories(fusion_nuclear_data_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_nuclear_data_fortran PUBLIC pb11::pb11 fusion_laboratory_fortran)

    add_library(fusion_thermal_burn_fortran STATIC fortran/fusion_thermal_burn_fortran.f90)
    add_library(pb11::fusion_thermal_burn_fortran ALIAS fusion_thermal_burn_fortran)
    set_target_properties(fusion_thermal_burn_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_thermal_burn_fortran)
    target_include_directories(fusion_thermal_burn_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_thermal_burn_fortran PUBLIC pb11::pb11)

    add_library(fusion_beam_fortran STATIC fortran/fusion_beam_fortran.f90)
    add_library(pb11::fusion_beam_fortran ALIAS fusion_beam_fortran)
    set_target_properties(
        fusion_beam_fortran
        PROPERTIES
            Fortran_MODULE_DIRECTORY
                "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
            EXPORT_NAME fusion_beam_fortran
    )
    target_include_directories(
        fusion_beam_fortran
        INTERFACE
            "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
            "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>"
    )
    target_link_libraries(fusion_beam_fortran PUBLIC pb11::pb11)

    add_library(fusion_rate_model_fortran STATIC fortran/fusion_rate_model_fortran.f90)
    add_library(pb11::fusion_rate_model_fortran ALIAS fusion_rate_model_fortran)
    set_target_properties(fusion_rate_model_fortran PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
        EXPORT_NAME fusion_rate_model_fortran)
    target_include_directories(fusion_rate_model_fortran INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>")
    target_link_libraries(fusion_rate_model_fortran PUBLIC pb11::pb11 fusion_beam_fortran)

    add_library(fusion_target_burn_fortran STATIC
                fortran/fusion_target_burn_fortran.f90)
    add_library(pb11::fusion_target_burn_fortran ALIAS
                fusion_target_burn_fortran)
    set_target_properties(
        fusion_target_burn_fortran
        PROPERTIES
            Fortran_MODULE_DIRECTORY
                "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
            EXPORT_NAME fusion_target_burn_fortran
    )
    target_include_directories(
        fusion_target_burn_fortran
        INTERFACE
            "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
            "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>"
    )
    target_link_libraries(fusion_target_burn_fortran PUBLIC
                          pb11::pb11 fusion_beam_fortran)

    add_library(fusion_products_fortran STATIC
                fortran/fusion_products_fortran.f90)
    add_library(pb11::fusion_products_fortran ALIAS fusion_products_fortran)
    set_target_properties(
        fusion_products_fortran
        PROPERTIES
            Fortran_MODULE_DIRECTORY
                "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
            EXPORT_NAME fusion_products_fortran
    )
    target_include_directories(
        fusion_products_fortran
        INTERFACE
            "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
            "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>"
    )
    target_link_libraries(fusion_products_fortran PUBLIC pb11::pb11)

    add_library(fusion_laboratory_fortran STATIC
                fortran/fusion_laboratory_fortran.f90)
    add_library(pb11::fusion_laboratory_fortran ALIAS fusion_laboratory_fortran)
    set_target_properties(
        fusion_laboratory_fortran
        PROPERTIES
            Fortran_MODULE_DIRECTORY
                "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
            EXPORT_NAME fusion_laboratory_fortran
    )
    target_include_directories(
        fusion_laboratory_fortran
        INTERFACE
            "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
            "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>"
    )
    target_link_libraries(fusion_laboratory_fortran PUBLIC pb11::pb11)

    add_library(fusion_spectrum_fortran STATIC
                fortran/fusion_spectrum_fortran.f90)
    add_library(pb11::fusion_spectrum_fortran ALIAS fusion_spectrum_fortran)
    set_target_properties(
        fusion_spectrum_fortran
        PROPERTIES
            Fortran_MODULE_DIRECTORY
                "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod"
            EXPORT_NAME fusion_spectrum_fortran
    )
    target_include_directories(
        fusion_spectrum_fortran
        INTERFACE
            "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran-mod>"
            "$<INSTALL_INTERFACE:${CMAKE_INSTALL_LIBDIR}/fortran/modules>"
    )
    target_link_libraries(fusion_spectrum_fortran PUBLIC pb11::pb11)
endif()

include(CTest)
option(PB11_BUILD_DIAGNOSTICS "Build optional diagnostic capture foundations" OFF)
if(PB11_BUILD_DIAGNOSTICS)
    add_subdirectory(diagnostics)
endif()
if(BUILD_TESTING)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND UNIX AND NOT APPLE)
        add_executable(test_fusion_birth_table_budget tests/test_fusion_birth_table_budget.cpp)
        target_include_directories(test_fusion_birth_table_budget PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
        target_link_libraries(test_fusion_birth_table_budget PRIVATE pb11::pb11)
        target_link_options(test_fusion_birth_table_budget PRIVATE "-Wl,--wrap=fusion_c_pb_thermal_birth_budget_grid")
        add_test(NAME fusion_birth_table_budget_tests COMMAND test_fusion_birth_table_budget)
    endif()
    if(PB11_FORTRAN_AVAILABLE)
        add_executable(test_fusion_birth_table_budget_fortran tests/test_fusion_birth_table_budget_fortran.f90)
        set_target_properties(test_fusion_birth_table_budget_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod/birth-table-budget")
        target_link_libraries(test_fusion_birth_table_budget_fortran PRIVATE pb11::fusion_birth_table_budget_fortran)
        add_test(NAME fusion_birth_table_budget_fortran_tests COMMAND test_fusion_birth_table_budget_fortran)
    endif()
    enable_language(C)
    add_executable(test_fusion_thermal_birth_budget tests/test_fusion_thermal_birth_budget.cpp)
    target_link_libraries(test_fusion_thermal_birth_budget PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_birth_budget_tests COMMAND test_fusion_thermal_birth_budget)
    add_executable(test_fusion_thermal_birth_budget_c tests/test_fusion_thermal_birth_budget_c.c)
    set_target_properties(test_fusion_thermal_birth_budget_c PROPERTIES LINKER_LANGUAGE CXX C_STANDARD 11)
    target_link_libraries(test_fusion_thermal_birth_budget_c PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_birth_budget_c_tests COMMAND test_fusion_thermal_birth_budget_c)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND UNIX AND NOT APPLE)
        add_executable(test_fusion_thermal_birth_budget_failure tests/test_fusion_thermal_birth_budget_failure.cpp)
        target_link_libraries(test_fusion_thermal_birth_budget_failure PRIVATE pb11::pb11)
        target_link_options(test_fusion_thermal_birth_budget_failure PRIVATE "-Wl,--wrap=fusion_c_three_equal_sequential_cm")
        add_test(NAME fusion_thermal_birth_budget_failure_tests COMMAND test_fusion_thermal_birth_budget_failure)
    endif()
    if(PB11_FORTRAN_AVAILABLE)
        add_executable(test_fusion_thermal_birth_budget_fortran tests/test_fusion_thermal_birth_budget_fortran.f90)
        set_target_properties(test_fusion_thermal_birth_budget_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-test-mod/thermal-birth-budget")
        target_link_libraries(test_fusion_thermal_birth_budget_fortran PRIVATE pb11::fusion_thermal_birth_budget_fortran)
        add_test(NAME fusion_thermal_birth_budget_fortran_tests COMMAND test_fusion_thermal_birth_budget_fortran)
    endif()
    add_executable(test_fusion_table_digest tests/test_fusion_table_digest.cpp)
    target_link_libraries(test_fusion_table_digest PRIVATE pb11::pb11)
    add_test(NAME fusion_table_digest_tests COMMAND test_fusion_table_digest)
    set_tests_properties(fusion_table_digest_tests PROPERTIES FIXTURES_SETUP table_digest_bytes)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(NAME fusion_table_digest_hashlib_tests COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_table_digest.py
            $<TARGET_FILE:test_fusion_table_digest> ${CMAKE_CURRENT_BINARY_DIR}/digest-oracle)
    endif()

    add_executable(test_pb11 tests/test_pb11.cpp)
    target_link_libraries(test_pb11 PRIVATE pb11::pb11)
    add_test(NAME pb11_unit_tests COMMAND test_pb11)

    add_executable(test_pb11_c tests/test_pb11_c.cpp)
    target_link_libraries(test_pb11_c PRIVATE pb11::pb11)
    add_test(NAME pb11_c_abi_tests COMMAND test_pb11_c)

    add_executable(test_pb11_source tests/test_pb11_source.cpp)
    target_link_libraries(test_pb11_source PRIVATE pb11::pb11)
    add_test(NAME pb11_instant_source_tests COMMAND test_pb11_source)

    add_executable(test_fusion_network tests/test_fusion_network.cpp)
    target_link_libraries(test_fusion_network PRIVATE pb11::pb11)
    add_test(NAME fusion_network_tests COMMAND test_fusion_network)

    add_executable(test_fusion_rates tests/test_fusion_rates.cpp)
    target_link_libraries(test_fusion_rates PRIVATE pb11::pb11)
    add_test(NAME fusion_rates_tests COMMAND test_fusion_rates)

    add_executable(test_fusion_cross_sections
                   tests/test_fusion_cross_sections.cpp)
    target_link_libraries(test_fusion_cross_sections PRIVATE pb11::pb11)
    target_include_directories(test_fusion_cross_sections PRIVATE ${Boost_INCLUDE_DIRS})
    add_test(NAME fusion_cross_sections_tests COMMAND test_fusion_cross_sections)

    add_executable(test_fusion_closed_box tests/test_fusion_closed_box.cpp)
    target_link_libraries(test_fusion_closed_box PRIVATE pb11::pb11)
    add_test(NAME fusion_closed_box_tests COMMAND test_fusion_closed_box)

    add_executable(test_fusion_boundary_energy tests/test_fusion_boundary_energy.cpp)
    target_link_libraries(test_fusion_boundary_energy PRIVATE pb11::pb11)
    add_test(NAME fusion_boundary_energy_tests COMMAND test_fusion_boundary_energy)
    add_executable(test_fusion_energy_work tests/test_fusion_energy_work.cpp)
    target_link_libraries(test_fusion_energy_work PRIVATE pb11::pb11)
    add_test(NAME fusion_energy_work_tests COMMAND test_fusion_energy_work)

    add_executable(test_fusion_radial_transport tests/test_fusion_radial_transport.cpp)
    target_link_libraries(test_fusion_radial_transport PRIVATE pb11::pb11)
    add_test(NAME fusion_radial_transport_tests COMMAND test_fusion_radial_transport)
    add_executable(test_fusion_kinetics tests/test_fusion_kinetics.cpp)
    target_link_libraries(test_fusion_kinetics PRIVATE pb11::pb11)
    add_test(NAME fusion_kinetics_tests COMMAND test_fusion_kinetics)

    add_executable(test_fusion_coulomb tests/test_fusion_coulomb.cpp)
    target_link_libraries(test_fusion_coulomb PRIVATE pb11::pb11)
    add_test(NAME fusion_coulomb_tests COMMAND test_fusion_coulomb)

    add_executable(test_fusion_slowing tests/test_fusion_slowing.cpp)
    target_link_libraries(test_fusion_slowing PRIVATE pb11::pb11)
    add_test(NAME fusion_slowing_tests COMMAND test_fusion_slowing)

    add_executable(test_fusion_rate_model tests/test_fusion_rate_model.cpp)
    target_link_libraries(test_fusion_rate_model PRIVATE pb11::pb11)
    add_test(NAME fusion_rate_model_tests COMMAND test_fusion_rate_model)

    add_executable(test_fusion_beam tests/test_fusion_beam.cpp)
    target_link_libraries(test_fusion_beam PRIVATE pb11::pb11)
    add_test(NAME fusion_beam_tests COMMAND test_fusion_beam)

    add_executable(test_fusion_transfer_rate tests/test_fusion_transfer_rate.cpp)
    target_link_libraries(test_fusion_transfer_rate PRIVATE pb11::pb11)
    add_test(NAME fusion_transfer_rate_tests COMMAND test_fusion_transfer_rate)
    add_executable(test_fusion_two_component tests/test_fusion_two_component.cpp)
    target_link_libraries(test_fusion_two_component PRIVATE pb11::pb11)
    add_test(NAME fusion_two_component_tests COMMAND test_fusion_two_component)

    add_executable(test_fusion_two_component_slowing tools/study_finite_temperature_split.cpp)
    target_compile_definitions(test_fusion_two_component_slowing PRIVATE FUSION_STUDY_PUBLIC_API=1)
    target_link_libraries(test_fusion_two_component_slowing PRIVATE pb11::pb11)
    add_test(NAME fusion_two_component_slowing_tests
        COMMAND test_fusion_two_component_slowing 1000 1000
            "${CMAKE_CURRENT_BINARY_DIR}/two-component-slowing.csv"
            "${CMAKE_CURRENT_BINARY_DIR}/two-component-slowing.log")

    add_executable(test_fusion_target_network tests/test_fusion_target_network.cpp)
    target_link_libraries(test_fusion_target_network PRIVATE pb11::pb11)
    add_test(NAME fusion_target_network_tests COMMAND test_fusion_target_network)
    add_executable(test_fusion_target_network_birth tests/test_fusion_target_network_birth.cpp)
    target_link_libraries(test_fusion_target_network_birth PRIVATE pb11::pb11)
    add_test(NAME fusion_target_network_birth_tests COMMAND test_fusion_target_network_birth)

    add_executable(test_fusion_handoff tests/test_fusion_handoff.cpp)
    target_link_libraries(test_fusion_handoff PRIVATE pb11::pb11)
    add_test(NAME fusion_handoff_tests COMMAND test_fusion_handoff)

    add_executable(test_fusion_source_rounding tests/test_fusion_source_rounding.cpp)
    target_link_libraries(test_fusion_source_rounding PRIVATE pb11::pb11)
    add_test(NAME fusion_source_rounding_tests COMMAND test_fusion_source_rounding)

    add_executable(test_fusion_coupled_floor tests/test_fusion_coupled_floor.cpp)
    target_link_libraries(test_fusion_coupled_floor PRIVATE pb11::pb11)
    add_test(NAME fusion_coupled_floor_tests COMMAND test_fusion_coupled_floor)

    # Internal measured-rounding regressions; assertions remain active in Release.
    foreach(rounding_case floor_rate_edges floor_precise kinetic_rounding)
        add_executable(test_fusion_${rounding_case} tests/test_fusion_${rounding_case}.cpp)
        target_include_directories(test_fusion_${rounding_case} PRIVATE src)
        target_link_libraries(test_fusion_${rounding_case} PRIVATE pb11::pb11)
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(test_fusion_${rounding_case} PRIVATE -UNDEBUG)
        elseif(MSVC)
            target_compile_options(test_fusion_${rounding_case} PRIVATE /UNDEBUG)
        endif()
        add_test(NAME fusion_${rounding_case}_tests COMMAND test_fusion_${rounding_case})
    endforeach()
    # A synthetic source provider exercises the real coupled entry point.
    # ELF linker wrapping is test-only; the installed library is unchanged.
    if(UNIX AND NOT APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        add_executable(test_fusion_mixed_floor_boundary tests/test_fusion_mixed_floor_boundary.cpp)
        target_link_libraries(test_fusion_mixed_floor_boundary PRIVATE pb11::pb11)
        target_link_options(test_fusion_mixed_floor_boundary PRIVATE "-Wl,--wrap=fusion_c_thermal_birth_grid")
        add_test(NAME fusion_mixed_floor_boundary_tests COMMAND test_fusion_mixed_floor_boundary strict)
        add_test(NAME fusion_mixed_floor_boundary_high_tests COMMAND test_fusion_mixed_floor_boundary high)
        add_test(NAME fusion_mixed_floor_boundary_subnormal_tests COMMAND test_fusion_mixed_floor_boundary subnormal)
    endif()

    add_executable(test_fusion_birth_floor tests/test_fusion_birth_floor.cpp)
    target_link_libraries(test_fusion_birth_floor PRIVATE pb11::pb11)
    add_test(NAME fusion_birth_floor_tests COMMAND test_fusion_birth_floor)

    add_executable(test_fusion_coupled_fast tests/test_fusion_coupled_fast.cpp)
    target_link_libraries(test_fusion_coupled_fast PRIVATE pb11::pb11)
    add_test(NAME fusion_coupled_fast_tests COMMAND test_fusion_coupled_fast)

    add_executable(test_fusion_coupled_sources_covered_budget tests/test_fusion_coupled_sources_covered_budget.cpp)
    target_link_libraries(test_fusion_coupled_sources_covered_budget PRIVATE pb11::pb11)
    add_test(NAME fusion_coupled_sources_covered_budget_tests COMMAND test_fusion_coupled_sources_covered_budget)

    add_executable(test_fusion_coupled_sources_budget tests/test_fusion_coupled_sources_budget.cpp)
    target_link_libraries(test_fusion_coupled_sources_budget PRIVATE pb11::pb11)
    add_test(NAME fusion_coupled_sources_budget_tests COMMAND test_fusion_coupled_sources_budget)
    if(PB11_FORTRAN_AVAILABLE)
        add_executable(test_fusion_coupled_sources_budget_fortran tests/test_fusion_coupled_sources_budget_fortran.f90)
        set_target_properties(test_fusion_coupled_sources_budget_fortran PROPERTIES
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-test-mod"
            LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_coupled_sources_budget_fortran PRIVATE pb11::fusion_coupled_sources_budget_fortran)
        add_test(NAME fusion_coupled_sources_budget_fortran_tests COMMAND test_fusion_coupled_sources_budget_fortran)
    endif()

    add_executable(test_fusion_coupled_thermal tests/test_fusion_coupled_thermal.cpp)
    target_link_libraries(test_fusion_coupled_thermal PRIVATE pb11::pb11)
    add_test(NAME fusion_coupled_thermal_tests COMMAND test_fusion_coupled_thermal)
    add_executable(test_fusion_beam_birth_table_bytes tests/test_fusion_beam_birth_table_bytes.cpp)
    target_link_libraries(test_fusion_beam_birth_table_bytes PRIVATE pb11::pb11)
    add_test(NAME fusion_beam_birth_table_bytes_tests COMMAND test_fusion_beam_birth_table_bytes)

    add_executable(test_fusion_beam_birth_table tests/test_fusion_beam_birth_table.cpp)
    target_link_libraries(test_fusion_beam_birth_table PRIVATE pb11::pb11)
    add_test(NAME fusion_beam_birth_table_tests COMMAND test_fusion_beam_birth_table)

    add_executable(test_fusion_birth_table tests/test_fusion_birth_table.cpp)
    target_link_libraries(test_fusion_birth_table PRIVATE pb11::pb11)
    add_test(NAME fusion_birth_table_tests COMMAND test_fusion_birth_table)
    add_executable(test_fusion_birth_table_parallel tests/test_fusion_birth_table_parallel.cpp)
    target_link_libraries(test_fusion_birth_table_parallel PRIVATE pb11::pb11)
    add_test(NAME fusion_birth_table_parallel_tests COMMAND test_fusion_birth_table_parallel)
    add_executable(test_fusion_birth_table_bytes tests/test_fusion_birth_table_bytes.cpp)
    target_link_libraries(test_fusion_birth_table_bytes PRIVATE pb11::pb11)
    add_test(NAME fusion_birth_table_bytes_tests COMMAND test_fusion_birth_table_bytes)
    add_executable(test_fusion_thermal_increment tests/test_fusion_thermal_increment.cpp)
    target_link_libraries(test_fusion_thermal_increment PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_increment_tests COMMAND test_fusion_thermal_increment)
    add_executable(test_fusion_coupled_table tests/test_fusion_coupled_table.cpp)
    target_link_libraries(test_fusion_coupled_table PRIVATE pb11::pb11)
    add_test(NAME fusion_coupled_table_tests COMMAND test_fusion_coupled_table)
    add_executable(study_birth_table tools/study_birth_table.cpp)
    target_link_libraries(study_birth_table PRIVATE pb11::pb11)
    add_executable(study_coupled_thermal tools/study_coupled_thermal.cpp)
    target_link_libraries(study_coupled_thermal PRIVATE pb11::pb11)
    add_executable(study_common_0p6ng tools/study_common_0p6ng.cpp)
    target_link_libraries(study_common_0p6ng PRIVATE pb11::pb11)

    add_executable(test_fusion_beam_birth_composition tests/test_fusion_beam_birth_composition.cpp)
    target_link_libraries(test_fusion_beam_birth_composition PRIVATE pb11::pb11)
    add_test(NAME fusion_beam_birth_composition_tests COMMAND test_fusion_beam_birth_composition)

    add_executable(test_fusion_beam_birth tests/test_fusion_beam_birth.cpp)
    target_link_libraries(test_fusion_beam_birth PRIVATE pb11::pb11)
    add_test(NAME fusion_beam_birth_tests COMMAND test_fusion_beam_birth)

    add_executable(test_fusion_thermal_pair_birth tests/test_fusion_thermal_pair_birth.cpp)
    target_link_libraries(test_fusion_thermal_pair_birth PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_pair_birth_tests COMMAND test_fusion_thermal_pair_birth)

    add_executable(test_fusion_thermal_birth tests/test_fusion_thermal_birth.cpp)
    target_link_libraries(test_fusion_thermal_birth PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_birth_tests COMMAND test_fusion_thermal_birth)

    # Include the private mapper implementation in this test translation unit;
    # do not export an internal mapping API solely for a numerical regression.
    add_executable(test_fusion_birth_mapper tests/test_fusion_birth_mapper.cpp)
    target_link_libraries(test_fusion_birth_mapper PRIVATE pb11::pb11)
    add_test(NAME fusion_birth_mapper_tests COMMAND test_fusion_birth_mapper)

    add_executable(test_fusion_thermal_birth_width tests/test_fusion_thermal_birth_width.cpp)
    target_link_libraries(test_fusion_thermal_birth_width PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_birth_width_tests COMMAND test_fusion_thermal_birth_width)

    add_executable(test_fusion_reaction_event tests/test_fusion_reaction_event.cpp)
    target_link_libraries(test_fusion_reaction_event PRIVATE pb11::pb11)
    add_test(NAME fusion_reaction_event_tests COMMAND test_fusion_reaction_event)

    add_executable(test_fusion_pb_source_bridge tests/test_fusion_pb_source_bridge.cpp)
    target_link_libraries(test_fusion_pb_source_bridge PRIVATE pb11::pb11)
    add_test(NAME fusion_pb_source_bridge_tests COMMAND test_fusion_pb_source_bridge)

    add_executable(test_fusion_pb_source_energy tests/test_fusion_pb_source_energy.cpp)
    target_link_libraries(test_fusion_pb_source_energy PRIVATE pb11::pb11)
    add_test(NAME fusion_pb_source_energy_tests COMMAND test_fusion_pb_source_energy)

    add_executable(test_fusion_pb_source_energy_fp tests/test_fusion_pb_source_energy_fp.cpp)
    target_link_libraries(test_fusion_pb_source_energy_fp PRIVATE pb11::pb11)
    add_test(NAME fusion_pb_source_energy_fp_tests COMMAND test_fusion_pb_source_energy_fp)

    add_executable(test_fusion_pb_lab_source_bridge tests/test_fusion_pb_lab_source_bridge.cpp)
    target_link_libraries(test_fusion_pb_lab_source_bridge PRIVATE pb11::pb11)
    add_test(NAME fusion_pb_lab_source_bridge_tests COMMAND test_fusion_pb_lab_source_bridge)

    add_executable(test_fusion_pb_lab_source_fp tests/test_fusion_pb_lab_source_fp.cpp)
    target_link_libraries(test_fusion_pb_lab_source_fp PRIVATE pb11::pb11)
    add_test(NAME fusion_pb_lab_source_fp_tests COMMAND test_fusion_pb_lab_source_fp)

    add_executable(test_fusion_pb_lab_source_state tests/test_fusion_pb_lab_source_state.cpp)
    target_link_libraries(test_fusion_pb_lab_source_state PRIVATE pb11::pb11)
    add_test(NAME fusion_pb_lab_source_state_tests COMMAND test_fusion_pb_lab_source_state)

    add_executable(test_fusion_pb_population tests/test_fusion_pb_population.cpp)
    target_link_libraries(test_fusion_pb_population PRIVATE pb11::pb11)
    add_test(NAME fusion_pb_population_tests COMMAND test_fusion_pb_population)

    add_executable(test_fusion_pb_birth tests/test_fusion_pb_birth.cpp)
    target_link_libraries(test_fusion_pb_birth PRIVATE pb11::pb11)
    add_test(NAME fusion_pb_birth_tests COMMAND test_fusion_pb_birth)

    add_executable(test_fusion_fsci tests/test_fusion_fsci.cpp)
    target_link_libraries(test_fusion_fsci PRIVATE pb11::pb11)
    add_test(NAME fusion_fsci_tests COMMAND test_fusion_fsci)

    add_executable(test_fusion_fast_moments tests/test_fusion_fast_moments.cpp)
    target_link_libraries(test_fusion_fast_moments PRIVATE pb11::pb11)
    add_test(NAME fusion_fast_moments_tests COMMAND test_fusion_fast_moments)
    add_executable(test_fusion_source_batch tests/test_fusion_source_batch.cpp)
    target_link_libraries(test_fusion_source_batch PRIVATE pb11::pb11)
    add_test(NAME fusion_source_batch_tests COMMAND test_fusion_source_batch)
    add_executable(test_fusion_kinetic_geometry tests/test_fusion_kinetic_geometry.cpp)
    target_link_libraries(test_fusion_kinetic_geometry PRIVATE pb11::pb11)
    add_test(NAME fusion_kinetic_geometry_tests COMMAND test_fusion_kinetic_geometry)
    add_executable(test_fusion_source_volume tests/test_fusion_source_volume.cpp)
    target_link_libraries(test_fusion_source_volume PRIVATE pb11::pb11)
    add_test(NAME fusion_source_volume_tests COMMAND test_fusion_source_volume)
    add_executable(test_fusion_numerical_increment tests/test_fusion_numerical_increment.cpp)
    target_link_libraries(test_fusion_numerical_increment PRIVATE pb11::pb11)
    add_test(NAME fusion_numerical_increment_tests COMMAND test_fusion_numerical_increment)

    add_executable(test_fusion_source_state_numerical tests/test_fusion_source_state_numerical.cpp)
    target_link_libraries(test_fusion_source_state_numerical PRIVATE pb11::pb11)
    add_test(NAME fusion_source_state_numerical_tests COMMAND test_fusion_source_state_numerical)

    add_executable(test_fusion_source_state tests/test_fusion_source_state.cpp)
    target_link_libraries(test_fusion_source_state PRIVATE pb11::pb11)
    add_test(NAME fusion_source_state_tests COMMAND test_fusion_source_state)
    add_executable(test_fusion_source_state_inert tests/test_fusion_source_state_inert.cpp)
    target_link_libraries(test_fusion_source_state_inert PRIVATE pb11::pb11)
    add_test(NAME fusion_source_state_inert_tests COMMAND test_fusion_source_state_inert)
    add_executable(test_fusion_coupled_restart tests/test_fusion_coupled_restart.cpp)
    target_link_libraries(test_fusion_coupled_restart PRIVATE pb11::pb11)
    add_test(NAME fusion_coupled_restart_tests COMMAND test_fusion_coupled_restart)


    add_executable(test_fusion_birth_packets tests/test_fusion_birth_packets.cpp)
    target_link_libraries(test_fusion_birth_packets PRIVATE pb11::pb11)
    add_test(NAME fusion_birth_packets_tests COMMAND test_fusion_birth_packets)

    add_executable(test_fusion_uniform_ensemble tests/test_fusion_uniform_ensemble.cpp)
    target_link_libraries(test_fusion_uniform_ensemble PRIVATE pb11::pb11)
    add_test(NAME fusion_uniform_ensemble_tests COMMAND test_fusion_uniform_ensemble)

    add_executable(test_fusion_thermal_sphere tests/test_fusion_thermal_sphere.cpp)
    target_link_libraries(test_fusion_thermal_sphere PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_sphere_tests COMMAND test_fusion_thermal_sphere)

    add_executable(test_fusion_thermal_markers tests/test_fusion_thermal_markers.cpp)
    target_link_libraries(test_fusion_thermal_markers PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_markers_tests COMMAND test_fusion_thermal_markers)
    add_executable(test_fusion_thermal_marker_resample tests/test_fusion_thermal_marker_resample.cpp)
    target_link_libraries(test_fusion_thermal_marker_resample PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_marker_resample_tests COMMAND test_fusion_thermal_marker_resample)

    add_executable(test_fusion_prompt_reduce tests/test_fusion_prompt_reduce.cpp)
    target_link_libraries(test_fusion_prompt_reduce PRIVATE pb11::pb11)
    add_test(NAME fusion_prompt_reduce_tests COMMAND test_fusion_prompt_reduce)

    add_executable(test_fusion_prompt_orbit tests/test_fusion_prompt_orbit.cpp)
    target_link_libraries(test_fusion_prompt_orbit PRIVATE pb11::pb11)
    add_test(NAME fusion_prompt_orbit_tests COMMAND test_fusion_prompt_orbit)

    add_executable(test_fusion_exl50u_lcfs_orbit
        tests/test_fusion_exl50u_lcfs_orbit.cpp)
    target_link_libraries(test_fusion_exl50u_lcfs_orbit PRIVATE pb11::pb11)
    add_test(NAME fusion_exl50u_lcfs_orbit_tests
        COMMAND test_fusion_exl50u_lcfs_orbit)

    find_package(Threads REQUIRED)
    add_executable(test_fusion_coupled_firstcall tests/test_fusion_coupled_firstcall.cpp)
    target_link_libraries(test_fusion_coupled_firstcall PRIVATE pb11::pb11 Threads::Threads)
    foreach(mode IN ITEMS unset empty one zero)
        add_test(NAME fusion_coupled_firstcall_${mode}_tests
            COMMAND ${CMAKE_COMMAND}
                -DTEST_PROGRAM=$<TARGET_FILE:test_fusion_coupled_firstcall>
                -DMODE=${mode}
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_fusion_coupled_firstcall.cmake)
    endforeach()
    add_executable(test_fusion_boundary_prepared tests/test_fusion_boundary_prepared.cpp)
    target_link_libraries(test_fusion_boundary_prepared PRIVATE pb11::pb11 Threads::Threads)
    add_test(NAME fusion_boundary_prepared_tests COMMAND test_fusion_boundary_prepared)

    add_executable(test_fusion_boundary_segment tests/test_fusion_boundary_segment.cpp)
    target_link_libraries(test_fusion_boundary_segment PRIVATE pb11::pb11)
    add_test(NAME fusion_boundary_segment_tests COMMAND test_fusion_boundary_segment)

    add_executable(test_fusion_magnetic_push tests/test_fusion_magnetic_push.cpp)
    target_link_libraries(test_fusion_magnetic_push PRIVATE pb11::pb11)
    add_test(NAME fusion_magnetic_push_tests COMMAND test_fusion_magnetic_push)

    add_executable(test_fusion_flux_boundary tests/test_fusion_flux_boundary.cpp)
    target_link_libraries(test_fusion_flux_boundary PRIVATE pb11::pb11)
    add_test(NAME fusion_flux_boundary_tests COMMAND test_fusion_flux_boundary)

    add_executable(test_fusion_flux_inverse tests/test_fusion_flux_inverse.cpp)
    target_link_libraries(test_fusion_flux_inverse PRIVATE pb11::pb11)
    add_test(NAME fusion_flux_inverse_tests COMMAND test_fusion_flux_inverse)

    add_executable(test_fusion_flux_core tests/test_fusion_flux_core.cpp)
    target_link_libraries(test_fusion_flux_core PRIVATE pb11::pb11)
    add_test(NAME fusion_flux_core_tests COMMAND test_fusion_flux_core)

    add_executable(test_fusion_flux_field tests/test_fusion_flux_field.cpp)
    target_link_libraries(test_fusion_flux_field PRIVATE pb11::pb11)
    add_test(NAME fusion_flux_field_tests COMMAND test_fusion_flux_field)

    add_executable(test_fusion_nuclear_data tests/test_fusion_nuclear_data.cpp)
    target_link_libraries(test_fusion_nuclear_data PRIVATE pb11::pb11)
    add_test(NAME fusion_nuclear_data_tests COMMAND test_fusion_nuclear_data)

    add_executable(study_nuclear_windows tools/study_nuclear_windows.cpp)
    target_include_directories(study_nuclear_windows PRIVATE ${Boost_INCLUDE_DIRS})
    target_link_libraries(study_nuclear_windows PRIVATE pb11::pb11)

    add_executable(validate_nuclear_birth tools/validate_nuclear_birth.cpp)
    target_link_libraries(validate_nuclear_birth PRIVATE pb11::pb11)
    add_test(NAME fusion_nuclear_birth_four_momentum_tests COMMAND validate_nuclear_birth)

    add_executable(test_fusion_thermal_burn tests/test_fusion_thermal_burn.cpp)
    target_link_libraries(test_fusion_thermal_burn PRIVATE pb11::pb11)
    add_test(NAME fusion_thermal_burn_tests COMMAND test_fusion_thermal_burn)

    add_executable(test_fusion_target_burn tests/test_fusion_target_burn.cpp)
    target_link_libraries(test_fusion_target_burn PRIVATE pb11::pb11)
    add_test(NAME fusion_target_burn_tests COMMAND test_fusion_target_burn)

    add_executable(test_fusion_products tests/test_fusion_products.cpp)
    target_link_libraries(test_fusion_products PRIVATE pb11::pb11)
    add_test(NAME fusion_products_tests COMMAND test_fusion_products)

    add_executable(test_fusion_laboratory tests/test_fusion_laboratory.cpp)
    target_link_libraries(test_fusion_laboratory PRIVATE pb11::pb11)
    add_test(NAME fusion_laboratory_tests COMMAND test_fusion_laboratory)

    add_executable(test_fusion_spectrum tests/test_fusion_spectrum.cpp)
    target_link_libraries(test_fusion_spectrum PRIVATE pb11::pb11)
    add_test(NAME fusion_spectrum_tests COMMAND test_fusion_spectrum)

    add_executable(test_fusion_alpha_grid tests/test_fusion_alpha_grid.cpp)
    target_link_libraries(test_fusion_alpha_grid PRIVATE pb11::pb11)
    add_test(NAME fusion_alpha_grid_tests COMMAND test_fusion_alpha_grid)

    add_executable(validate_alpha_grid tools/validate_alpha_grid.cpp)
    target_link_libraries(validate_alpha_grid PRIVATE pb11::pb11)

    if(PB11_FORTRAN_AVAILABLE)
        add_executable(test_pb11_fortran tests/test_pb11_fortran.f90)
        set_target_properties(test_pb11_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_pb11_fortran PRIVATE pb11::fortran)
        add_test(NAME pb11_fortran_binding_tests COMMAND test_pb11_fortran)

        add_executable(test_fusion_fortran tests/test_fusion_fortran.f90)
        set_target_properties(test_fusion_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_fortran PRIVATE pb11::fusion_fortran)
        add_test(NAME fusion_fortran_binding_tests COMMAND test_fusion_fortran)

        add_executable(test_fusion_kinetics_fortran
                       tests/test_fusion_kinetics_fortran.f90)
        set_target_properties(test_fusion_kinetics_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_kinetics_fortran PRIVATE
                              pb11::fusion_kinetics_fortran)
        add_test(NAME fusion_kinetics_fortran_binding_tests
                 COMMAND test_fusion_kinetics_fortran)

        add_executable(test_fusion_rate_model_fortran tests/test_fusion_rate_model_fortran.f90)
        set_target_properties(test_fusion_rate_model_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_rate_model_fortran PRIVATE pb11::fusion_rate_model_fortran)
        add_test(NAME fusion_rate_model_fortran_binding_tests COMMAND test_fusion_rate_model_fortran)

        add_executable(test_fusion_beam_fortran
                       tests/test_fusion_beam_fortran.f90)
        set_target_properties(test_fusion_beam_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_beam_fortran PRIVATE
                              pb11::fusion_beam_fortran)
        add_test(NAME fusion_beam_fortran_binding_tests
                 COMMAND test_fusion_beam_fortran)

        add_executable(test_fusion_energy_work_fortran tests/test_fusion_energy_work_fortran.f90)
        set_target_properties(test_fusion_energy_work_fortran PROPERTIES LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_energy_work_fortran PRIVATE pb11::fusion_energy_work_fortran)
        add_test(NAME fusion_energy_work_fortran_binding_tests COMMAND test_fusion_energy_work_fortran)

        add_executable(test_fusion_radial_transport_fortran
                       tests/test_fusion_radial_transport_fortran.f90)
        set_target_properties(test_fusion_radial_transport_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_radial_transport_fortran PRIVATE
            pb11::fusion_radial_transport_fortran)
        add_test(NAME fusion_radial_transport_fortran_binding_tests
                 COMMAND test_fusion_radial_transport_fortran)

        add_executable(test_fusion_two_component_fortran
                       tests/test_fusion_two_component_fortran.f90)
        set_target_properties(test_fusion_two_component_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_two_component_fortran PRIVATE
            pb11::fusion_two_component_fortran)
        add_test(NAME fusion_two_component_fortran_binding_tests
                 COMMAND test_fusion_two_component_fortran)

        add_executable(test_fusion_handoff_fortran tests/test_fusion_handoff_fortran.f90)
        set_target_properties(test_fusion_handoff_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_handoff_fortran PRIVATE pb11::fusion_handoff_fortran)
        add_test(NAME fusion_handoff_fortran_binding_tests COMMAND test_fusion_handoff_fortran)

        add_executable(test_fusion_birth_floor_fortran tests/test_fusion_birth_floor_fortran.f90)
        set_target_properties(test_fusion_birth_floor_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_birth_floor_fortran PRIVATE pb11::fusion_birth_floor_fortran)
        add_test(NAME fusion_birth_floor_fortran_binding_tests COMMAND test_fusion_birth_floor_fortran)

        add_executable(test_fusion_table_digest_fortran tests/test_fusion_table_digest.f90)
        set_target_properties(test_fusion_table_digest_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod-tests")
        target_link_libraries(test_fusion_table_digest_fortran PRIVATE pb11::fusion_beam_birth_table_fortran)
        add_test(NAME fusion_table_digest_fortran_tests COMMAND test_fusion_table_digest_fortran
            ${CMAKE_CURRENT_BINARY_DIR}/thermal-digest.bin ${CMAKE_CURRENT_BINARY_DIR}/beam-digest.bin)
        set_tests_properties(fusion_table_digest_fortran_tests PROPERTIES FIXTURES_REQUIRED table_digest_bytes)

        add_executable(test_fusion_beam_birth_table_bytes_fortran tests/test_fusion_beam_birth_table_bytes.f90)
        set_target_properties(test_fusion_beam_birth_table_bytes_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod-tests")
        target_link_libraries(test_fusion_beam_birth_table_bytes_fortran PRIVATE pb11::fusion_beam_birth_table_fortran)
        add_test(NAME fusion_beam_birth_table_bytes_fortran_tests COMMAND test_fusion_beam_birth_table_bytes_fortran)

        add_executable(test_fusion_beam_birth_table_fortran tests/test_fusion_beam_birth_table_fortran.f90)
        set_target_properties(test_fusion_beam_birth_table_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod-tests")
        target_link_libraries(test_fusion_beam_birth_table_fortran PRIVATE pb11::fusion_beam_birth_table_fortran)
        add_test(NAME fusion_beam_birth_table_fortran_binding_tests COMMAND test_fusion_beam_birth_table_fortran)

        add_executable(test_fusion_birth_table_fortran tests/test_fusion_birth_table_fortran.f90)
        set_target_properties(test_fusion_birth_table_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_birth_table_fortran PRIVATE pb11::fusion_birth_table_fortran)
        add_test(NAME fusion_birth_table_fortran_binding_tests COMMAND test_fusion_birth_table_fortran)
        add_executable(test_fusion_birth_table_bytes_fortran tests/test_fusion_birth_table_bytes.f90)
        set_target_properties(test_fusion_birth_table_bytes_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_birth_table_bytes_fortran PRIVATE pb11::fusion_birth_table_fortran)
        add_test(NAME fusion_birth_table_bytes_fortran_tests COMMAND test_fusion_birth_table_bytes_fortran)
        add_executable(test_fusion_coupled_thermal_fortran tests/test_fusion_coupled_thermal_fortran.f90)
        set_target_properties(test_fusion_coupled_thermal_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_coupled_thermal_fortran PRIVATE pb11::fusion_coupled_thermal_fortran)
        add_test(NAME fusion_coupled_thermal_fortran_binding_tests COMMAND test_fusion_coupled_thermal_fortran)

        add_executable(test_fusion_birth_packets_fortran tests/test_fusion_birth_packets_fortran.f90 tests/fusion_birth_packets_layout.cpp)
        set_target_properties(test_fusion_birth_packets_fortran PROPERTIES
            LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_birth_packets_fortran PRIVATE fusion_coupled_sources_floor_fortran)
        add_test(NAME fusion_birth_packets_fortran_tests COMMAND test_fusion_birth_packets_fortran)

        add_executable(test_fusion_coupled_sources_floor_fortran tests/test_fusion_coupled_sources_floor_fortran.f90)
        set_target_properties(test_fusion_coupled_sources_floor_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_coupled_sources_floor_fortran PRIVATE pb11::fusion_coupled_sources_floor_fortran)
        add_test(NAME fusion_coupled_sources_floor_fortran_binding_tests COMMAND test_fusion_coupled_sources_floor_fortran)

        add_executable(test_fusion_coupled_sources_fortran tests/test_fusion_coupled_sources_fortran.f90)
        set_target_properties(test_fusion_coupled_sources_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_coupled_sources_fortran PRIVATE
            pb11::fusion_coupled_sources_fortran pb11::fusion_beam_birth_table_fortran)
        add_test(NAME fusion_coupled_sources_fortran_binding_tests COMMAND test_fusion_coupled_sources_fortran)

        add_executable(test_fusion_coupled_fast_fortran tests/test_fusion_coupled_fast_fortran.f90)
        set_target_properties(test_fusion_coupled_fast_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_coupled_fast_fortran PRIVATE pb11::fusion_coupled_fast_fortran)
        add_test(NAME fusion_coupled_fast_fortran_binding_tests COMMAND test_fusion_coupled_fast_fortran)

        add_executable(test_fusion_target_network_fortran tests/test_fusion_target_network_fortran.f90)
        set_target_properties(test_fusion_target_network_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_target_network_fortran PRIVATE pb11::fusion_target_network_fortran)
        add_test(NAME fusion_target_network_fortran_binding_tests COMMAND test_fusion_target_network_fortran)

        add_executable(test_fusion_beam_birth_fortran tests/test_fusion_beam_birth_fortran.f90)
        set_target_properties(test_fusion_beam_birth_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_beam_birth_fortran PRIVATE pb11::fusion_beam_birth_fortran)
        add_test(NAME fusion_beam_birth_fortran_binding_tests COMMAND test_fusion_beam_birth_fortran)

        add_executable(test_fusion_thermal_pair_birth_fortran tests/test_fusion_thermal_pair_birth_fortran.f90)
        set_target_properties(test_fusion_thermal_pair_birth_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_thermal_pair_birth_fortran PRIVATE pb11::fusion_thermal_birth_fortran)
        add_test(NAME fusion_thermal_pair_birth_fortran_binding_tests COMMAND test_fusion_thermal_pair_birth_fortran)

        add_executable(test_fusion_thermal_birth_fortran tests/test_fusion_thermal_birth_fortran.f90)
        set_target_properties(test_fusion_thermal_birth_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_thermal_birth_fortran PRIVATE pb11::fusion_thermal_birth_fortran)
        add_test(NAME fusion_thermal_birth_fortran_binding_tests COMMAND test_fusion_thermal_birth_fortran)

        add_executable(test_fusion_reaction_event_fortran tests/test_fusion_reaction_event_fortran.f90)
        set_target_properties(test_fusion_reaction_event_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_reaction_event_fortran PRIVATE pb11::fusion_reaction_event_fortran)
        add_test(NAME fusion_reaction_event_fortran_binding_tests COMMAND test_fusion_reaction_event_fortran)

        add_executable(test_fusion_pb_population_fortran tests/test_fusion_pb_population_fortran.f90)
        set_target_properties(test_fusion_pb_population_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_pb_population_fortran PRIVATE pb11::fusion_pb_population_fortran pb11::fusion_nuclear_data_fortran)
        add_test(NAME fusion_pb_population_fortran_binding_tests COMMAND test_fusion_pb_population_fortran)

        add_executable(test_fusion_pb_birth_fortran tests/test_fusion_pb_birth_fortran.f90)
        set_target_properties(test_fusion_pb_birth_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_pb_birth_fortran PRIVATE pb11::fusion_pb_birth_fortran)
        add_test(NAME fusion_pb_birth_fortran_binding_tests COMMAND test_fusion_pb_birth_fortran)

        add_executable(test_fusion_pb_source_bridge_fortran
                       tests/test_fusion_pb_source_bridge_fortran.f90)
        set_target_properties(test_fusion_pb_source_bridge_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_pb_source_bridge_fortran PRIVATE
            pb11::fusion_pb_source_bridge_fortran)
        add_test(NAME fusion_pb_source_bridge_fortran_binding_tests
                 COMMAND test_fusion_pb_source_bridge_fortran)

        add_executable(test_fusion_pb_lab_source_bridge_fortran
                       tests/test_fusion_pb_lab_source_bridge_fortran.f90)
        set_target_properties(test_fusion_pb_lab_source_bridge_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_pb_lab_source_bridge_fortran PRIVATE
            pb11::fusion_pb_lab_source_bridge_fortran)
        add_test(NAME fusion_pb_lab_source_bridge_fortran_binding_tests
                 COMMAND test_fusion_pb_lab_source_bridge_fortran)

        add_executable(test_fusion_fsci_fortran tests/test_fusion_fsci_fortran.f90)
        set_target_properties(test_fusion_fsci_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_fsci_fortran PRIVATE pb11::fusion_fsci_fortran)
        add_test(NAME fusion_fsci_fortran_binding_tests COMMAND test_fusion_fsci_fortran)

        add_executable(test_fusion_fast_moments_fortran tests/test_fusion_fast_moments_fortran.f90)
        set_target_properties(test_fusion_fast_moments_fortran PROPERTIES POSITION_INDEPENDENT_CODE ON LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_fast_moments_fortran PRIVATE pb11::fusion_fast_moments_fortran)
        add_test(NAME fusion_fast_moments_fortran_tests COMMAND test_fusion_fast_moments_fortran)
        add_executable(test_fusion_kinetic_geometry_fortran tests/test_fusion_kinetic_geometry_fortran.f90)
        set_target_properties(test_fusion_kinetic_geometry_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_kinetic_geometry_fortran PRIVATE pb11::fusion_kinetic_geometry_fortran)
        add_test(NAME fusion_kinetic_geometry_fortran_binding_tests COMMAND test_fusion_kinetic_geometry_fortran)
        add_executable(test_fusion_source_state_numerical_fortran tests/test_fusion_source_state_numerical_fortran.f90)
        set_target_properties(test_fusion_source_state_numerical_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_source_state_numerical_fortran PRIVATE pb11::fusion_source_state_numerical_fortran)
        add_test(NAME fusion_source_state_numerical_fortran_binding_tests COMMAND test_fusion_source_state_numerical_fortran)

        add_executable(test_fusion_source_volume_fortran tests/test_fusion_source_volume_fortran.f90)
        set_target_properties(test_fusion_source_volume_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_source_volume_fortran PRIVATE pb11::fusion_source_volume_fortran)
        add_test(NAME fusion_source_volume_fortran_binding_tests COMMAND test_fusion_source_volume_fortran)
        add_executable(test_fusion_source_state_fortran tests/test_fusion_source_state_fortran.f90)
        set_target_properties(test_fusion_source_state_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_source_state_fortran PRIVATE pb11::fusion_source_state_fortran)
        add_test(NAME fusion_source_state_fortran_binding_tests COMMAND test_fusion_source_state_fortran)
        add_executable(test_source_grid_fortran tests/test_source_grid_fortran.f90)
        set_target_properties(test_source_grid_fortran PROPERTIES LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-grid-fortran-mod")
        target_link_libraries(test_source_grid_fortran PRIVATE pb11::fusion_source_state_fortran)
        add_test(NAME source_grid_fortran_binding_tests COMMAND test_source_grid_fortran)


        add_executable(test_fusion_nuclear_data_fortran tests/test_fusion_nuclear_data_fortran.f90)
        set_target_properties(test_fusion_nuclear_data_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_nuclear_data_fortran PRIVATE pb11::fusion_nuclear_data_fortran)
        add_test(NAME fusion_nuclear_data_fortran_binding_tests COMMAND test_fusion_nuclear_data_fortran)

        add_executable(test_fusion_thermal_burn_fortran tests/test_fusion_thermal_burn_fortran.f90)
        set_target_properties(test_fusion_thermal_burn_fortran PROPERTIES
            LINKER_LANGUAGE Fortran
            Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-fortran-mod")
        target_link_libraries(test_fusion_thermal_burn_fortran PRIVATE pb11::fusion_thermal_burn_fortran)
        add_test(NAME fusion_thermal_burn_fortran_binding_tests COMMAND test_fusion_thermal_burn_fortran)

        add_executable(test_fusion_target_burn_fortran
                       tests/test_fusion_target_burn_fortran.f90)
        set_target_properties(test_fusion_target_burn_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_target_burn_fortran PRIVATE
                              pb11::fusion_target_burn_fortran)
        add_test(NAME fusion_target_burn_fortran_binding_tests
                 COMMAND test_fusion_target_burn_fortran)

        add_executable(test_fusion_products_fortran
                       tests/test_fusion_products_fortran.f90)
        set_target_properties(test_fusion_products_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_products_fortran PRIVATE
                              pb11::fusion_products_fortran)
        add_test(NAME fusion_products_fortran_binding_tests
                 COMMAND test_fusion_products_fortran)

        add_executable(test_fusion_laboratory_fortran
                       tests/test_fusion_laboratory_fortran.f90)
        set_target_properties(test_fusion_laboratory_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_laboratory_fortran PRIVATE
                              pb11::fusion_laboratory_fortran)
        add_test(NAME fusion_laboratory_fortran_binding_tests
                 COMMAND test_fusion_laboratory_fortran)

        add_executable(test_fusion_spectrum_fortran
                       tests/test_fusion_spectrum_fortran.f90)
        set_target_properties(test_fusion_spectrum_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_spectrum_fortran PRIVATE
                              pb11::fusion_spectrum_fortran)
        add_test(NAME fusion_spectrum_fortran_binding_tests
                 COMMAND test_fusion_spectrum_fortran)

        add_executable(test_fusion_alpha_grid_fortran
                       tests/test_fusion_alpha_grid_fortran.f90)
        set_target_properties(test_fusion_alpha_grid_fortran PROPERTIES
                              POSITION_INDEPENDENT_CODE ON
                              LINKER_LANGUAGE Fortran)
        target_link_libraries(test_fusion_alpha_grid_fortran PRIVATE
                              pb11::fusion_spectrum_fortran)
        add_test(NAME fusion_alpha_grid_fortran_binding_tests
                 COMMAND test_fusion_alpha_grid_fortran)
    endif()
endif()

install(
    TARGETS pb11
    EXPORT pb11Targets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
if(PB11_FORTRAN_AVAILABLE)
    install(
        TARGETS pb11_fortran fusion_fortran fusion_energy_work_fortran fusion_kinetics_fortran fusion_radial_transport_fortran
                fusion_two_component_fortran fusion_handoff_fortran fusion_birth_floor_fortran fusion_thermal_burn_fortran fusion_nuclear_data_fortran fusion_source_state_fortran fusion_source_volume_fortran fusion_source_state_numerical_fortran fusion_kinetic_geometry_fortran fusion_fast_moments_fortran
                fusion_beam_fortran fusion_rate_model_fortran fusion_target_burn_fortran fusion_target_network_fortran fusion_fsci_fortran fusion_pb_birth_fortran fusion_pb_population_fortran fusion_pb_source_bridge_fortran fusion_pb_lab_source_bridge_fortran fusion_reaction_event_fortran
                fusion_products_fortran fusion_thermal_birth_fortran fusion_thermal_birth_budget_fortran fusion_beam_birth_fortran fusion_birth_table_fortran fusion_birth_table_budget_fortran fusion_beam_birth_table_fortran fusion_coupled_thermal_fortran fusion_coupled_fast_fortran fusion_coupled_sources_fortran fusion_coupled_sources_floor_fortran fusion_coupled_sources_budget_fortran
                fusion_laboratory_fortran fusion_spectrum_fortran
        EXPORT pb11Targets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
    install(
        DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran-mod/"
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/fortran/modules"
        FILES_MATCHING PATTERN "*.mod"
    )
endif()
install(
    FILES include/pb11.hpp include/pb11_c.h include/pb11_source.h
          include/fusion_network.h include/fusion_rates.h
          include/fusion_cross_sections.h include/fusion_kinetics.h include/fusion_radial_transport.h include/fusion_energy_work.h
          include/fusion_coulomb.h include/fusion_beam.h include/fusion_rate_model.h
          include/fusion_target_burn.h include/fusion_target_network.h include/fusion_two_component.h include/fusion_handoff.h include/fusion_birth_floor.h
          include/fusion_thermal_burn.h include/fusion_nuclear_data.h include/fusion_source_state.h include/fusion_kinetic_geometry.h include/fusion_fast_moments.h include/fusion_flux_field.h include/fusion_flux_core.h include/fusion_flux_inverse.h include/fusion_flux_boundary.h include/fusion_magnetic_push.h include/fusion_boundary_segment.h include/fusion_prompt_orbit.h include/fusion_prompt_reduce.h include/fusion_thermal_markers.h
          include/fusion_products.h include/fusion_laboratory.h
          include/fusion_nuclear_coulomb.h include/fusion_alpha_amplitudes.h
          include/fusion_alpha_spectrum.h include/fusion_beam_birth_table.h include/fusion_birth_table.h include/fusion_birth_table_budget.h include/fusion_coupled_thermal.h include/fusion_coupled_fast.h include/fusion_coupled_sources.h include/fusion_coupled_sources_budget.h include/fusion_thermal_birth.h include/fusion_thermal_birth_budget.h include/fusion_beam_birth.h include/fusion_pb_birth.h include/fusion_pb_population.h include/fusion_pb_source_bridge.h include/fusion_pb_lab_source_bridge.h include/fusion_reaction_event.h
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)
install(
    EXPORT pb11Targets
    NAMESPACE pb11::
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/pb11_reaction"
)

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/pb11_reactionConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/pb11_reactionConfig.cmake"
    INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/pb11_reaction"
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/pb11_reactionConfigVersion.cmake"
    COMPATIBILITY SameMajorVersion
)
install(
    FILES
        "${CMAKE_CURRENT_BINARY_DIR}/pb11_reactionConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/pb11_reactionConfigVersion.cmake"
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/pb11_reaction"
)
