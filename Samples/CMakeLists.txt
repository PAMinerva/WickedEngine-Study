cmake_minimum_required(VERSION 3.19)
project(WickedSamples LANGUAGES C CXX)

# Build the engine once, without the editor or the upstream example targets.
get_filename_component(WICKED_ROOT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)
set(WICKED_EDITOR OFF)
set(WICKED_TESTS OFF)
set(WICKED_IMGUI_EXAMPLE OFF)
set(WICKED_LINUX_TEMPLATE OFF)
set(WICKED_WINDOWS_TEMPLATE OFF)
add_subdirectory("${WICKED_ROOT_DIR}" engine EXCLUDE_FROM_ALL)

# The engine sets ABI and platform options on its directory.
get_directory_property(wicked_options DIRECTORY "${WICKED_ROOT_DIR}" COMPILE_OPTIONS)
get_directory_property(wicked_defines DIRECTORY "${WICKED_ROOT_DIR}" COMPILE_DEFINITIONS)
add_compile_options(${wicked_options})
add_compile_definitions(${wicked_defines})
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# These directories belong to the original Wicked Engine checkout (c7cb0dd).
set(upstream_samples
    Example_ImGui Example_ImGui_Docking Template_Linux Template_MacOS
    Template_Windows Template_iOS Tests)
file(GLOB entries CONFIGURE_DEPENDS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}" "*")
add_custom_target(AllSamples)
foreach(sample IN LISTS entries)
    if (NOT IS_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/${sample}" OR
        sample IN_LIST upstream_samples OR sample MATCHES "^[.]")
        continue()
    endif()
    if (NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${sample}/CMakeLists.txt")
        message(FATAL_ERROR "Missing Samples/${sample}/CMakeLists.txt")
    endif()

    message(STATUS "Including sample: ${sample}")
    add_subdirectory("${sample}")
    if (NOT TARGET "${sample}")
        message(FATAL_ERROR "Samples/${sample} must define an executable named ${sample}")
    endif()
    get_target_property(kind "${sample}" TYPE)
    if (NOT kind STREQUAL "EXECUTABLE")
        message(FATAL_ERROR "The ${sample} target must be an executable")
    endif()
    add_dependencies(AllSamples "${sample}")

    # Keep each program's runtime data and shader cache separate.
    install(TARGETS "${sample}" RUNTIME DESTINATION "${sample}" COMPONENT Samples)
    install(DIRECTORY "$<TARGET_FILE_DIR:${sample}>/runtime"
            DESTINATION "${sample}" COMPONENT Samples OPTIONAL)
    if (WIN32)
        install(FILES "${WICKED_ROOT_DIR}/WickedEngine/dxcompiler.dll"
                DESTINATION "${sample}" COMPONENT Samples)
    endif()
    file(GLOB notes CONFIGURE_DEPENDS "${sample}/*.md" "${sample}/LICENSE*")
    if (notes)
        install(FILES ${notes} DESTINATION "${sample}" COMPONENT Samples)
    endif()
endforeach()

install(FILES "${WICKED_ROOT_DIR}/LICENSE.txt" DESTINATION . COMPONENT Samples
        RENAME LICENSE-WickedEngine.txt)
install(FILES "${WICKED_ROOT_DIR}/third_party_software.txt" README.md
        DESTINATION . COMPONENT Samples)
