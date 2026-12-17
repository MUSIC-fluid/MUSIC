set (SOURCES
    u_derivative.cpp
    dissipative.cpp
    init.cpp
    reconst.cpp
    minmod.cpp
    music.cpp
    cornelius.cpp
    hydro_source_base.cpp
    hydro_source_strings.cpp
    hydro_source_ampt.cpp
    hydro_source_TATB.cpp
    hydro_source_Tmunu.cpp 
    hydro_source_event_averaged.cpp
    pretty_ostream.cpp
    grid_info.cpp
    util.cpp
    read_in_parameters.cpp
    advance.cpp
    fields.cpp
    eos.cpp
    eos_base.cpp
    eos_idealgas.cpp
    eos_EOSQ.cpp
    eos_s95p.cpp
    eos_WB.cpp
    eos_hotQCD.cpp
    eos_best.cpp
    eos_neos.cpp
    eos_UH.cpp
    eos_1DGenerator.cpp
    eos_4D.cpp
    evolve.cpp
    emoji.cpp
    music_logo.cpp
    HydroinfoMUSIC.cpp
    transport_coeffs.cpp
    device/device_hydro.cpp
    )
if (GSL_FOUND)
    set(SOURCES ${SOURCES}
        freeze.cpp
        freeze_pseudo.cpp
        reso_decay.cpp
        )
endif()

set(CompileFlags "")
if (photon_emission)
    list(APPEND SOURCES em_emission.cpp)
    string(APPEND CompileFlags " -DMUSIC_WITH_PHOTON_EMISSION")
    set(PHOTON_LIBS hydro_photonEmission)
endif ()
if (metal)
    # the kernel headers and the Metal entry points as one C string
    set(MSL_INPUTS
        ${CMAKE_CURRENT_SOURCE_DIR}/device/device_defs.h
        ${CMAKE_CURRENT_SOURCE_DIR}/device/device_eos.h
        ${CMAKE_CURRENT_SOURCE_DIR}/device/device_ideal.h
        ${CMAKE_CURRENT_SOURCE_DIR}/device/device_visc.h
        ${CMAKE_CURRENT_SOURCE_DIR}/device/device_strings.h
        ${CMAKE_CURRENT_SOURCE_DIR}/device/device_diag.h
        ${CMAKE_CURRENT_SOURCE_DIR}/device/metal_kernels.metal)
    set(MSL_BUNDLE ${CMAKE_CURRENT_BINARY_DIR}/metal_source.inc)
    string(REPLACE ";" "\\;" MSL_INPUTS_ARG "${MSL_INPUTS}")
    add_custom_command(OUTPUT ${MSL_BUNDLE}
        COMMAND ${CMAKE_COMMAND} -DOUT=${MSL_BUNDLE}
                "-DINPUTS=${MSL_INPUTS_ARG}"
                -P ${CMAKE_SOURCE_DIR}/cmake/bundle_msl.cmake
        DEPENDS ${MSL_INPUTS} ${CMAKE_SOURCE_DIR}/cmake/bundle_msl.cmake
        COMMENT "Bundling the Metal kernel source")
    set_source_files_properties(device/metal_backend.m PROPERTIES
        COMPILE_OPTIONS "-fobjc-arc;-I${CMAKE_CURRENT_BINARY_DIR}"
        OBJECT_DEPENDS ${MSL_BUNDLE})
    set(SOURCES ${SOURCES} device/metal_backend.m ${MSL_BUNDLE})
    set(CompileFlags "${CompileFlags} -DMUSIC_WITH_METAL")
    set(METAL_LIBS "-framework Metal" "-framework Foundation" objc)
endif (metal)
if (cuda)
    set(SOURCES ${SOURCES} device/cuda_backend.cu)
    set(CompileFlags "${CompileFlags} -DMUSIC_WITH_CUDA")
    set(CUDA_LIBS CUDA::cudart)
endif (cuda)

add_library(${libname} SHARED ${SOURCES})
target_link_libraries (${libname} ${METAL_LIBS} ${CUDA_LIBS} ${OPENMP_LIBS} ${PHOTON_LIBS})
if (photon_emission)
    # the fallback for parameters.dat and ph_rates/ not found in the run dir
    target_compile_definitions(${libname} PRIVATE
        MUSIC_PHOTON_DATA_DIR="${PHOTON_DATA_DIR}")
endif ()
if (APPLE)
    set(CompileFlags "${CompileFlags} -DAPPLE")
endif (APPLE)
if (GSL_FOUND)
    set(CompileFlags "${CompileFlags} -DGSL")
    target_link_libraries (${libname} ${GSL_LIBRARIES})
endif()
set_target_properties (${libname} PROPERTIES COMPILE_FLAGS "${CompileFlags}")
install(TARGETS ${libname} DESTINATION ${CMAKE_HOME_DIRECTORY})

if (unittest)
    add_executable (unittest_reconst.e reconst_unittest.cpp)
    target_link_libraries (unittest_reconst.e ${libname})
    install(TARGETS unittest_reconst.e DESTINATION ${CMAKE_HOME_DIRECTORY})

    add_executable (unittest_grid.e grid_unittest.cpp)
    target_link_libraries (unittest_grid.e ${libname})
    install(TARGETS unittest_grid.e DESTINATION ${CMAKE_HOME_DIRECTORY})

    add_executable (unittest_cell.e cell_unittest.cpp)
    target_link_libraries (unittest_cell.e ${libname})
    install(TARGETS unittest_cell.e DESTINATION ${CMAKE_HOME_DIRECTORY})

    add_executable (unittest_minmod.e minmod_unittest.cpp)
    target_link_libraries (unittest_minmod.e ${libname})
    install(TARGETS unittest_minmod.e DESTINATION ${CMAKE_HOME_DIRECTORY})

    find_package(Threads REQUIRED)
    add_executable (unittest_bugfix.e bugfix_unittest.cpp)
    target_link_libraries (unittest_bugfix.e ${libname} Threads::Threads)
    install(TARGETS unittest_bugfix.e DESTINATION ${CMAKE_HOME_DIRECTORY})

    # driver for the in-memory history check in tests/integration
    add_executable (integration_hydro_memory.e integration_hydro_memory.cpp)
    target_link_libraries (integration_hydro_memory.e ${libname})
else (unittest)
    if (link_with_lib)
        add_executable (${exename} main.cpp)
        target_link_libraries (${exename} ${libname})
    else (link_with_lib)
        add_executable (${exename} main.cpp ${SOURCES})
        target_link_libraries (${exename} ${METAL_LIBS} ${CUDA_LIBS} ${OPENMP_LIBS} ${PHOTON_LIBS})
        if (GSL_FOUND)
            target_link_libraries (${exename} ${GSL_LIBRARIES})
        endif (GSL_FOUND)
    endif (link_with_lib)
    set_target_properties (${exename} PROPERTIES COMPILE_FLAGS "${CompileFlags}")
    install(TARGETS ${exename} DESTINATION ${CMAKE_HOME_DIRECTORY})
endif (unittest)
