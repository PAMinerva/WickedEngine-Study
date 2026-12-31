cmake_minimum_required(VERSION 3.19)
project(Snow LANGUAGES C CXX)

# The shared Samples build already supplies the engine and its compiler flags.
# Keep Snow standalone when copied into an unmodified Wicked Engine checkout.
get_filename_component(WICKED_ROOT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
if (NOT TARGET WickedEngine)
    set(WICKED_EDITOR OFF)
    set(WICKED_TESTS OFF)
    set(WICKED_IMGUI_EXAMPLE OFF)
    set(WICKED_LINUX_TEMPLATE OFF)
    set(WICKED_WINDOWS_TEMPLATE OFF)
    add_subdirectory("${WICKED_ROOT_DIR}" engine EXCLUDE_FROM_ALL)
    get_directory_property(engine_flags DIRECTORY "${WICKED_ROOT_DIR}" COMPILE_OPTIONS)
    get_directory_property(engine_defines DIRECTORY "${WICKED_ROOT_DIR}" COMPILE_DEFINITIONS)
    add_compile_options(${engine_flags})
    add_compile_definitions(${engine_defines})
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

file(GLOB SNOW_SHADERS CONFIGURE_DEPENDS shaders/*.hlsl shaders/*.hlsli shaders/*.h)
# DXC compiles these at runtime with the entry points selected by Renderer.cpp.
set_source_files_properties(${SNOW_SHADERS} PROPERTIES HEADER_FILE_ONLY TRUE VS_TOOL_OVERRIDE "None")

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
target_precompile_headers(Snow PRIVATE <WickedEngine.h>)
if (MSVC)
    target_compile_options(Snow PRIVATE /bigobj)
    # Renderer.cpp has per-build definitions that are absent from the shared PCH.
    set_source_files_properties(Renderer.cpp PROPERTIES SKIP_PRECOMPILE_HEADERS ON)
endif()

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

set(SNOW_ASSET_DIR "${CMAKE_CURRENT_SOURCE_DIR}/assets")
set(SNOW_ENGINE_DIR "${WICKED_ROOT_DIR}/WickedEngine")
if (WIN32 AND NOT SNOW_LIVE_SHADERS)
    # main() switches to the executable directory before loading resources.
    # Keep host paths out of the Windows build, including when cross-compiling.
    set(copy_tree copy_directory)
    if (CMAKE_VERSION VERSION_GREATER_EQUAL 3.26)
        set(copy_tree copy_directory_if_different)
    endif()
    set(runtime "$<TARGET_FILE_DIR:Snow>/runtime")
    add_custom_target(SnowRuntime
        COMMAND ${CMAKE_COMMAND} -E ${copy_tree} "${SNOW_ASSET_DIR}" "${runtime}/assets"
        COMMAND ${CMAKE_COMMAND} -E ${copy_tree} "${SNOW_ENGINE_DIR}/shaders" "${runtime}/WickedEngine/shaders"
        COMMAND ${CMAKE_COMMAND} -E ${copy_tree} "${SNOW_SHADER_DIR}" "${runtime}/Snow/${SNOW_SHADER_KEY}"
        VERBATIM)
    add_dependencies(Snow SnowRuntime)
    set(SNOW_ASSET_DIR "runtime/assets")
    set(SNOW_ENGINE_DIR "runtime/WickedEngine")
    set(SNOW_SHADER_DIR "runtime/Snow/${SNOW_SHADER_KEY}")
endif()
target_compile_definitions(Snow PRIVATE
    SNOW_ASSETS="${SNOW_ASSET_DIR}/" SNOW_ENGINE_SOURCES="${SNOW_ENGINE_DIR}/")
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
