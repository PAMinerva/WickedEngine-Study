cmake_minimum_required(VERSION 3.19)
project(Snow LANGUAGES C CXX)

# Configure this directory as a standalone project. The upstream checkout
# supplies its usual WickedEngine target, with no sample registration there.
get_filename_component(WICKED_ROOT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
set(WICKED_EDITOR OFF)
set(WICKED_TESTS OFF)
set(WICKED_IMGUI_EXAMPLE OFF)
set(WICKED_LINUX_TEMPLATE OFF)
set(WICKED_WINDOWS_TEMPLATE OFF)
add_subdirectory("${WICKED_ROOT_DIR}" engine EXCLUDE_FROM_ALL)

# Match the engine's directory-level compiler settings (including RTTI).
get_directory_property(engine_flags DIRECTORY "${WICKED_ROOT_DIR}" COMPILE_OPTIONS)
get_directory_property(engine_defines DIRECTORY "${WICKED_ROOT_DIR}" COMPILE_DEFINITIONS)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

file(GLOB SNOW_SHADERS CONFIGURE_DEPENDS shaders/*.hlsl shaders/*.hlsli shaders/*.h)
set_source_files_properties(${SNOW_SHADERS} PROPERTIES HEADER_FILE_ONLY TRUE)

# In c7cb0dd tinygltf::FsCallbacks has an uninitialized user_data pointer.
# Value-initialize it in Snow's build tree only. Use the original source
# directly once the upstream importer no longer needs this fix.
set(SNOW_IMPORTER "${WICKED_ROOT_DIR}/Editor/ModelImporter_GLTF.cpp")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${SNOW_IMPORTER}")
file(READ "${SNOW_IMPORTER}" importer)
if (importer MATCHES "tinygltf::FsCallbacks callbacks;")
    string(REPLACE "tinygltf::FsCallbacks callbacks;" "tinygltf::FsCallbacks callbacks{};" importer "${importer}")
    set(SNOW_IMPORTER "${CMAKE_CURRENT_BINARY_DIR}/ModelImporter_GLTF.cpp")
    file(CONFIGURE OUTPUT "${SNOW_IMPORTER}" CONTENT "${importer}" @ONLY)
    set_source_files_properties("${SNOW_IMPORTER}" PROPERTIES INCLUDE_DIRECTORIES "${WICKED_ROOT_DIR}/Editor")
endif()
unset(importer)

add_executable(Snow
    "${SNOW_IMPORTER}"
    main.cpp Snow.cpp Controls.cpp Tour.cpp Overlay.cpp NativeSnow.cpp
    Simulation.cpp Granules.cpp Canopy.cpp Landscape.cpp Renderer.cpp
    Snow.h Simulation.h Landscape.h Renderer.h tests/Smoke.h ${SNOW_SHADERS})
target_link_libraries(Snow PRIVATE WickedEngine)
target_compile_options(Snow PRIVATE ${engine_flags})
target_precompile_headers(Snow PRIVATE <WickedEngine.h>)
target_compile_definitions(Snow PRIVATE
    ${engine_defines}
    SNOW_ASSETS="${CMAKE_CURRENT_SOURCE_DIR}/assets/"
    SNOW_ENGINE_SOURCES="${WICKED_ROOT_DIR}/WickedEngine/")

# Compile each executable against its own source snapshot. It may be
# launched while shader code or the shared constant-buffer layout is
# being edited for the next build. Never let those layouts cross.
option(SNOW_LIVE_SHADERS "Read unbuilt shader edits when starting Snow (development only)" OFF)
mark_as_advanced(SNOW_LIVE_SHADERS)
if (SNOW_LIVE_SHADERS)
    set(SNOW_SHADER_DIR "${CMAKE_CURRENT_SOURCE_DIR}/shaders")
    set(SNOW_SHADER_KEY "live")
else()
    set(SNOW_SHADER_INPUTS "")
    foreach(src IN LISTS SNOW_SHADERS)
        file(SHA256 "${src}" digest)
        string(APPEND SNOW_SHADER_INPUTS "${digest}")
    endforeach()
    string(SHA256 SNOW_SHADER_KEY "${SNOW_SHADER_INPUTS}")
    string(SUBSTRING "${SNOW_SHADER_KEY}" 0 16 SNOW_SHADER_KEY)
    set(SNOW_SHADER_DIR "${CMAKE_CURRENT_BINARY_DIR}/source/${SNOW_SHADER_KEY}")
    foreach(src IN LISTS SNOW_SHADERS)
        get_filename_component(name "${src}" NAME)
        configure_file("${src}" "${SNOW_SHADER_DIR}/${name}" COPYONLY)
    endforeach()
endif()
set_property(SOURCE Renderer.cpp APPEND PROPERTY COMPILE_DEFINITIONS
    SNOW_SHADERS="${SNOW_SHADER_DIR}/" SNOW_SHADER_KEY="${SNOW_SHADER_KEY}")
set_target_properties(Snow PROPERTIES FOLDER Samples
    VS_DEBUGGER_WORKING_DIRECTORY "$<TARGET_FILE_DIR:Snow>")
if (WIN32)
    set(SNOW_DXC dxcompiler.dll)
else()
    set(SNOW_DXC libdxcompiler.so)
endif()
add_custom_command(TARGET Snow POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${WICKED_ROOT_DIR}/WickedEngine/${SNOW_DXC}" "$<TARGET_FILE_DIR:Snow>"
    VERBATIM)

if (UNIX)
    # These are interactive GPU tests with an SDL surface. Only run when
    # explicitly requested, leaving headless engine builds unaffected.
    add_custom_target(SnowCheck
        COMMAND $<TARGET_FILE:Snow> --smoke --width 960 --height 540
        COMMAND $<TARGET_FILE:Snow> --smoke --width 960 --height 540 --native
        COMMAND $<TARGET_FILE:Snow> --smoke --width 960 --height 540 --compact
        DEPENDS Snow
        USES_TERMINAL VERBATIM)
endif()
