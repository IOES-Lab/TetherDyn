# Copyright 2026 POSIM contributors
# SPDX-License-Identifier: Apache-2.0
cmake_minimum_required(VERSION 3.18)
project(tetherdyn LANGUAGES CXX)

find_program(CARGO_EXECUTABLE cargo REQUIRED)

set(RUST_TARGET_DIR "${CMAKE_CURRENT_BINARY_DIR}/cargo_target")
set(RUST_LIB "${RUST_TARGET_DIR}/release/libtetherdyn.a")
file(GLOB RUST_SOURCES CONFIGURE_DEPENDS src/*.rs)
add_custom_command(
  OUTPUT "${RUST_LIB}"
  COMMAND ${CARGO_EXECUTABLE} build --release --locked --offline
    --target-dir "${RUST_TARGET_DIR}"
  DEPENDS ${RUST_SOURCES} "${CMAKE_CURRENT_SOURCE_DIR}/src/cable/qr.rs" Cargo.toml Cargo.lock
  WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
  COMMENT "Building the Rust tether solver"
  VERBATIM)
add_custom_target(tether_rust ALL
  DEPENDS "${RUST_LIB}"
  COMMENT "Checking the tether solver archive")

include(CTest)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
set(_td_cmake "${CMAKE_INSTALL_LIBDIR}/cmake/TetherDyn")
configure_package_config_file(cmake/TetherDynConfig.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/TetherDynConfig.cmake"
  INSTALL_DESTINATION "${_td_cmake}"
  PATH_VARS CMAKE_INSTALL_LIBDIR CMAKE_INSTALL_INCLUDEDIR)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/TetherDynConfigVersion.cmake"
  VERSION 1.2.0 COMPATIBILITY ExactVersion)
install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/TetherDynConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/TetherDynConfigVersion.cmake"
  DESTINATION "${_td_cmake}")
install(FILES "${RUST_LIB}"
  DESTINATION "${CMAKE_INSTALL_LIBDIR}" RENAME libtetherdyn.a)
install(FILES include/tetherdyn.h DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")

if(BUILD_TESTING)
  enable_language(C)
  find_package(Threads REQUIRED)
  add_executable(tether_example examples/tetherdyn.c)
  add_dependencies(tether_example tether_rust)
  target_include_directories(tether_example PRIVATE include)
  target_compile_features(tether_example PRIVATE c_std_11)
  target_link_libraries(tether_example PRIVATE
    "${RUST_LIB}" Threads::Threads ${CMAKE_DL_LIBS} m)
  add_test(NAME tether_c_example COMMAND tether_example)
  add_test(NAME tether_slack
    COMMAND ${CARGO_EXECUTABLE} run --locked --offline --example slack
      --target-dir "${RUST_TARGET_DIR}" -- 0.01
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
  add_test(NAME tether_rust_tests
    COMMAND ${CARGO_EXECUTABLE} test --locked --offline
      --target-dir "${RUST_TARGET_DIR}"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
endif()
