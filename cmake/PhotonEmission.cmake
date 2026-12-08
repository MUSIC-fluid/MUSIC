function(add_photon_emission)
    set(photon_revision 3f79b2bfbb24f79924681be57515c155027bac2f)
    set(photon_url
        "https://github.com/chunshen1987/photonEmission_hydroInterface/archive/${photon_revision}.tar.gz")
    set(photon_sha256
        96cc3d55b6bfdf59ec16fc0ab9c403206a19f599548d4221f08838f3f36430b8)
    if (NOT GSL_FOUND)
        message(FATAL_ERROR "photon_emission=ON requires GSL")
    endif ()
    find_package(HDF5 REQUIRED COMPONENTS C)
    find_program(PATCH_EXECUTABLE patch)
    if (NOT PATCH_EXECUTABLE)
        message(FATAL_ERROR "photon_emission=ON requires the patch command")
    endif ()

    # Download the pinned commit from GitHub and check its hash. The archive
    # is kept in the build directory, so later configures reuse it. Keep an
    # unpatched snapshot for the standalone reference and the run inputs.
    set(photon_archive
        "${CMAKE_BINARY_DIR}/photonEmission_hydroInterface-${photon_revision}.tar.gz")
    if (EXISTS "${photon_archive}")
        file(SHA256 "${photon_archive}" photon_archive_hash)
        if (NOT photon_archive_hash STREQUAL photon_sha256)
            file(REMOVE "${photon_archive}")
        endif ()
    endif ()
    if (NOT EXISTS "${photon_archive}")
        message(STATUS "Downloading photonEmission_hydroInterface ${photon_revision}")
        file(DOWNLOAD "${photon_url}" "${photon_archive}"
             EXPECTED_HASH SHA256=${photon_sha256}
             TLS_VERIFY ON
             STATUS download_status)
        list(GET download_status 0 download_code)
        if (NOT download_code EQUAL 0)
            list(GET download_status 1 download_error)
            file(REMOVE "${photon_archive}")
            message(FATAL_ERROR
                "Cannot download photonEmission_hydroInterface at "
                "${photon_revision} from ${photon_url}: ${download_error}")
        endif ()
    endif ()

    set(photon_extract "${CMAKE_BINARY_DIR}/photon_emission_download")
    set(photon_upstream "${CMAKE_BINARY_DIR}/photon_emission_upstream")
    file(REMOVE_RECURSE "${photon_extract}" "${photon_upstream}")
    file(MAKE_DIRECTORY "${photon_extract}" "${photon_upstream}")
    execute_process(COMMAND "${CMAKE_COMMAND}" -E tar xzf "${photon_archive}"
                    WORKING_DIRECTORY "${photon_extract}"
                    RESULT_VARIABLE extract_status)
    set(photon_tree
        "${photon_extract}/photonEmission_hydroInterface-${photon_revision}")
    if (NOT extract_status STREQUAL "0" OR NOT IS_DIRECTORY "${photon_tree}")
        message(FATAL_ERROR "Cannot extract pinned photon package ${photon_revision}")
    endif ()
    foreach (entry CMakeLists.txt src photonParameters.input ph_rates)
        file(RENAME "${photon_tree}/${entry}" "${photon_upstream}/${entry}")
    endforeach ()
    file(REMOVE_RECURSE "${photon_extract}")
    message(STATUS "Photon emission revision: ${photon_revision}")
    # MUSIC falls back to this copy of photonParameters.input and ph_rates/
    set(PHOTON_DATA_DIR "${photon_upstream}" PARENT_SCOPE)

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
