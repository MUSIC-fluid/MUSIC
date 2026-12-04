function(add_photon_emission)
    if (NOT EXISTS "${PHOTON_EMISSION_SOURCE_DIR}/src/PhotonEmission.cpp")
        message(FATAL_ERROR "Set PHOTON_EMISSION_SOURCE_DIR to the photonEmission_hydroInterface dev checkout")
    endif ()
    if (NOT GSL_FOUND)
        message(FATAL_ERROR "photon_emission=ON requires GSL")
    endif ()
    find_package(HDF5 REQUIRED COMPONENTS C)
    find_program(PATCH_EXECUTABLE patch)
    if (NOT PATCH_EXECUTABLE)
        message(FATAL_ERROR "photon_emission=ON requires the patch command")
    endif ()

    # Use the upstream source list and apply the streaming API in the build
    # tree. The standalone package and its checkout can be used independently.
    set(photon_source "${CMAKE_BINARY_DIR}/photon_emission_source")
    file(MAKE_DIRECTORY "${photon_source}")
    file(GLOB photon_files "${PHOTON_EMISSION_SOURCE_DIR}/src/*.cpp"
                          "${PHOTON_EMISSION_SOURCE_DIR}/src/*.h")
    foreach (source IN LISTS photon_files)
        get_filename_component(name "${source}" NAME)
        configure_file("${source}" "${photon_source}/${name}" COPYONLY)
    endforeach ()
    configure_file("${PHOTON_EMISSION_SOURCE_DIR}/src/CMakeLists.txt"
                   "${photon_source}/CMakeLists.txt" COPYONLY)
    configure_file("${CMAKE_SOURCE_DIR}/cmake/photon-emission-streaming.patch"
                   "${photon_source}/streaming.patch" COPYONLY)
    execute_process(COMMAND "${PATCH_EXECUTABLE}" -s -f -F 0 -p1 -i streaming.patch
                    WORKING_DIRECTORY "${photon_source}"
                    RESULT_VARIABLE patch_status)
    if (NOT patch_status STREQUAL "0")
        message(FATAL_ERROR "Cannot apply the MUSIC streaming API. Use photonEmission_hydroInterface dev revision d712d98.")
    endif ()

    set(libname hydro_photonEmission)
    set(exename hydro_photonEmission.e)
    set(link_with_lib ON)
    add_subdirectory("${photon_source}" "${CMAKE_BINARY_DIR}/photon_emission"
                     EXCLUDE_FROM_ALL)
    target_include_directories(hydro_photonEmission PUBLIC
                               "${photon_source}" ${HDF5_INCLUDE_DIRS})
endfunction()
