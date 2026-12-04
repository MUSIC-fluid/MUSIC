function(add_photon_emission)
    set(photon_revision 6bb0c716fbd69f220799bbabd330595a9463f921)
    if (NOT GIT_FOUND)
        message(FATAL_ERROR "photon_emission=ON requires Git to read the pinned photon package")
    endif ()
    if (NOT GSL_FOUND)
        message(FATAL_ERROR "photon_emission=ON requires GSL")
    endif ()
    find_package(HDF5 REQUIRED COMPONENTS C)
    find_program(PATCH_EXECUTABLE patch)
    if (NOT PATCH_EXECUTABLE)
        message(FATAL_ERROR "photon_emission=ON requires the patch command")
    endif ()

    # Read the pinned Git tree so the build is independent of the repository's
    # checked-out branch and local changes. Keep an unpatched snapshot for the
    # standalone reference and the matching run inputs.
    set(photon_upstream "${CMAKE_BINARY_DIR}/photon_emission_upstream")
    set(photon_archive "${CMAKE_BINARY_DIR}/photon_emission_upstream.tar")
    execute_process(
        COMMAND "${GIT_EXECUTABLE}" -C "${PHOTON_EMISSION_SOURCE_DIR}"
                archive --format=tar "--output=${photon_archive}"
                "${photon_revision}" CMakeLists.txt src parameters.dat ph_rates
        RESULT_VARIABLE archive_status
        ERROR_VARIABLE archive_error)
    if (NOT archive_status STREQUAL "0")
        message(FATAL_ERROR
            "Cannot archive photonEmission_hydroInterface at ${photon_revision}. "
            "Set PHOTON_EMISSION_SOURCE_DIR to a Git repository containing this commit.\n"
            "${archive_error}")
    endif ()
    file(MAKE_DIRECTORY "${photon_upstream}")
    execute_process(COMMAND "${CMAKE_COMMAND}" -E tar xf "${photon_archive}"
                    WORKING_DIRECTORY "${photon_upstream}"
                    RESULT_VARIABLE extract_status)
    file(REMOVE "${photon_archive}")
    if (NOT extract_status STREQUAL "0")
        message(FATAL_ERROR "Cannot extract pinned photon package ${photon_revision}")
    endif ()
    message(STATUS "Photon emission revision: ${photon_revision}")

    # Embed the upstream library statically and give its legacy reader cell
    # type a distinct name so both hydro interfaces can share a translation unit.
    set(photon_source "${CMAKE_BINARY_DIR}/photon_emission_source")
    file(MAKE_DIRECTORY "${photon_source}")
    file(GLOB photon_files "${photon_upstream}/src/*.cpp"
                          "${photon_upstream}/src/*.h")
    foreach (source IN LISTS photon_files)
        get_filename_component(name "${source}" NAME)
        configure_file("${source}" "${photon_source}/${name}" COPYONLY)
    endforeach ()
    configure_file("${photon_upstream}/src/CMakeLists.txt"
                   "${photon_source}/CMakeLists.txt" COPYONLY)
    configure_file("${CMAKE_SOURCE_DIR}/cmake/photon-emission-embedding.patch"
                   "${photon_source}/embedding.patch" COPYONLY)
    execute_process(COMMAND "${PATCH_EXECUTABLE}" -s -f -F 0 -p1 -i embedding.patch
                    WORKING_DIRECTORY "${photon_source}"
                    RESULT_VARIABLE patch_status)
    if (NOT patch_status STREQUAL "0")
        message(FATAL_ERROR "Cannot apply the MUSIC embedding patch to photon package ${photon_revision}")
    endif ()

    set(libname hydro_photonEmission)
    set(exename hydro_photonEmission.e)
    set(link_with_lib ON)
    add_subdirectory("${photon_source}" "${CMAKE_BINARY_DIR}/photon_emission"
                     EXCLUDE_FROM_ALL)
    target_include_directories(hydro_photonEmission PUBLIC
                               "${photon_source}" ${HDF5_INCLUDE_DIRS})
endfunction()
