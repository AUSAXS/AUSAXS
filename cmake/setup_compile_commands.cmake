function(setup_compile_commands)
    option(ALLOW_UNKNOWN_ARCHITECTURE
        "Allow building on unknown CPU architectures (no -march flag applied)"
        OFF
    )

    ############################################
    ##             Safety checks              ##
    ############################################
    # Intended for the CI test runners: they build optimized, but must still exercise the internal
    # checks, since production code is never supposed to reach those paths in the first place.
    option(SAFE_CHECKS
        "Enable asserts, bounds and sanity checks in optimized builds. Implied by Debug builds."
        OFF
    )
    mark_as_advanced(SAFE_CHECKS)

    add_compile_definitions("$<$<OR:$<CONFIG:DEBUG>,$<BOOL:${SAFE_CHECKS}>>:DEBUG=1>")
    if (SAFE_CHECKS)
        foreach(config RELEASE RELWITHDEBINFO MINSIZEREL)
            foreach(lang C CXX)
                string(REPLACE "-DNDEBUG" "" _stripped "${CMAKE_${lang}_FLAGS_${config}}")
                string(REPLACE "/DNDEBUG" "" _stripped "${_stripped}")
                set(CMAKE_${lang}_FLAGS_${config} "${_stripped}" PARENT_SCOPE)
            endforeach()
        endforeach()
    endif()

    ############################################
    ##          Architecture mapping          ##
    ############################################
    string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" SYS_ARCH)
    set(MARCH_FLAGS_amd64        "-march=x86-64-v3")
    set(MARCH_FLAGS_x86_64       "-march=x86-64-v3")
    set(MARCH_FLAGS_i386         "-march=i686")
    set(MARCH_FLAGS_i686         "-march=i686")
    set(MARCH_FLAGS_aarch64      "-march=armv8-a")
    set(MARCH_FLAGS_arm64        "-march=armv8-a")
    set(MARCH_FLAGS_armhf        "-march=armv7-a")
    set(MARCH_FLAGS_armv7l       "-march=armv7-a")
    set(MARCH_FLAGS_ppc64el      "-mcpu=power9")
    set(MARCH_FLAGS_ppc64le      "-mcpu=power9")
    set(MARCH_FLAGS_riscv64      "-march=rv64gc")
    set(MARCH_FLAGS_loong64      "-march=loongarch64")
    set(MARCH_FLAGS_loongarch64  "-march=loongarch64")
    set(MARCH_FLAGS_s390x        "-march=z13")

    if (NOT EMSCRIPTEN AND NOT DEFINED MARCH_FLAGS_${SYS_ARCH})
        if (ALLOW_UNKNOWN_ARCHITECTURE)
            message(WARNING
                "Unknown architecture '${SYS_ARCH}'. Proceeding without -march flag.")
        else()
            message(FATAL_ERROR
                "Unknown architecture '${SYS_ARCH}'. "
                "Enable -DALLOW_UNKNOWN_ARCHITECTURE=ON to proceed anyway.")
        endif()
    endif()

    # Resolve the ARCH option:
    #   "native" → -march=native
    #   "auto"   → -march=native for Debug, per-architecture default otherwise
    #   anything else → passed directly as -march=<value>
    string(TOLOWER "${ARCH}" _arch_lower)
    if (EMSCRIPTEN)
        set(MARCH_FLAG "")
    elseif (_arch_lower STREQUAL "native")
        set(MARCH_FLAG "-march=native")
    elseif (_arch_lower STREQUAL "auto")
        if (CMAKE_BUILD_TYPE STREQUAL "Debug")
            set(MARCH_FLAG "-march=native")
        else()
            set(MARCH_FLAG "${MARCH_FLAGS_${SYS_ARCH}}")
        endif()
    else()
        set(MARCH_FLAG "-march=${ARCH}")
    endif()

    ############################################
    ##    Per-compiler optimisation flags     ##
    ############################################
    set(CompilerFlags "")

    if (CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
        # MSVC uses the /arch: flags below in place of -march
        add_compile_definitions(NOMINMAX BUILD_EXPORT_DLL)
        list(APPEND CompilerFlags
            /fp:fast
            /Zm500
            /wd4267 # disable size_t --> int, unsigned int conversions
            /wd4244 # disable double --> float,int conversions
        )

        string(TOLOWER "${CMAKE_CXX_COMPILER_ARCHITECTURE_ID}" _msvc_target)
        if (_msvc_target STREQUAL "x64")
            set(MARCH_FLAG /arch:AVX2)
        elseif (_msvc_target STREQUAL "arm64")
            set(MARCH_FLAG /arch:armv8.0)
        else()
            set(MARCH_FLAG "")
        endif()
        list(APPEND CompilerFlags ${MARCH_FLAG})
        set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded" PARENT_SCOPE)

        # only the test binaries need this: they link the DLL and reach into the library internals, so their export set is every symbol.
        if (BUILD_TESTS)
            set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS TRUE PARENT_SCOPE)
        endif()

    else()
        list(APPEND CompilerFlags
            -O3
            -ffast-math
            -fno-finite-math-only
            -pipe
            "$<$<CONFIG:Debug>:-g>"
            "$<$<CONFIG:Debug>:-Wall>"
            "$<$<CONFIG:Debug>:-Wpedantic>"
            "$<$<CONFIG:Debug>:-Wextra>"
        )

        if (CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
            # -march is not supported on arm64 Apple targets; the SDK/toolchain handles targeting.
            # Use CMAKE_OSX_ARCHITECTURES when explicitly set (CI), otherwise fall back to the
            # host processor. Suppress -march whenever the target includes arm64 (covers both
            # single arm64 and universal arm64;x86_64 builds).
            if (CMAKE_OSX_ARCHITECTURES)
                set(_MARCH_TARGET "${CMAKE_OSX_ARCHITECTURES}")
            else()
                set(_MARCH_TARGET "${SYS_ARCH}")
            endif()
            if (_MARCH_TARGET MATCHES "arm64")
                set(MARCH_FLAG "")
            endif()

        endif()

        # In a shared library built with -fPIC, gcc assumes that every exported function may be replaced at load time
        # (LD_PRELOAD), so it neither inlines one nor calls it directly, even inside its own library: small functions such as
        # grid::Grid::to_xyz are called through the PLT from the loops. Nothing relies on replacing them. clang already assumes
        # this, and Mach-O and DLLs have no such interposition.
        if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
            list(APPEND CompilerFlags -fno-semantic-interposition)
        endif()

        list(APPEND CompilerFlags ${MARCH_FLAG})
    endif()

    # Print chosen compile configuration for debugging/CI visibility
    message(STATUS "Chosen compiler commands:")
    message(STATUS "setup_compile_commands: Detected architecture: ${SYS_ARCH}")
    message(STATUS "setup_compile_commands: using architecture flag '${MARCH_FLAG}'")
    message(STATUS "setup_compile_commands: and additional flags ${CompilerFlags}")

    add_compile_options(${CompilerFlags})

endfunction()
