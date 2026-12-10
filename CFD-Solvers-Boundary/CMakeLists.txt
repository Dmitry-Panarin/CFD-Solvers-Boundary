# Вычислительное ядро не зависит от приложения, проверок и экспериментов.
add_library(cfd_core STATIC
  "numerics/rk4.hpp"
  "boundary_layer/blasius.hpp"
  "boundary_layer/blasius.cpp"
  "io/csv_export.hpp"
  "io/csv_export.cpp"
  "boundary_layer/falkner_skan.cpp"
  "numerics/similarity_profile.cpp"
  "flow/flow.cpp"
  "simulation/advection.cpp"
  "io/experiment_export.cpp"
)
target_include_directories(cfd_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_compile_features(cfd_core PUBLIC cxx_std_20)

add_executable(CFD-Solvers-Boundary "CFD-Solvers-Boundary.cpp" "CFD-Solvers-Boundary.h")
target_compile_definitions(CFD-Solvers-Boundary PRIVATE CFD_VERSION="${CFD_VERSION}")
target_link_libraries(CFD-Solvers-Boundary PRIVATE cfd_core)

add_executable(cfd_benchmarks "${PROJECT_SOURCE_DIR}/benchmarks/blasius_benchmark.cpp")
target_link_libraries(cfd_benchmarks PRIVATE cfd_core)

if(BUILD_TESTING)
  add_executable(cfd_tests "${PROJECT_SOURCE_DIR}/tests/numerical_tests.cpp")
  target_link_libraries(cfd_tests PRIVATE cfd_core)
  foreach(group IN ITEMS rk4 blasius_rhs blasius_ivp blasius_shooting blasius_topfer csv_export)
    add_test(NAME ${group} COMMAND cfd_tests ${group})
  endforeach()
  add_executable(cfd_flow_tests "${PROJECT_SOURCE_DIR}/tests/flow_tests.cpp")
  target_link_libraries(cfd_flow_tests PRIVATE cfd_core)
  foreach(group IN ITEMS falkner_skan interpolation field metrics particles experiment_export)
    add_test(NAME ${group} COMMAND cfd_flow_tests ${group})
  endforeach()
endif()

if(CFD_BUILD_VISUALIZER)
  include(FetchContent)
  set(BUILD_EXAMPLES OFF CACHE BOOL "Build raylib examples" FORCE)
  FetchContent_Declare(raylib
    GIT_REPOSITORY https://github.com/raysan5/raylib.git
    GIT_TAG c1ab645ca298a2801097931d1079b10ff7eb9df8
  )
  FetchContent_MakeAvailable(raylib)
  add_executable(cfd_visualizer "visualization/main.cpp" "visualization/render.cpp")
  # Шрифт встраивается, чтобы запуск не зависел от рабочего каталога и системных шрифтов.
  set(font_file "${CMAKE_CURRENT_SOURCE_DIR}/visualization/assets/JetBrainsMono-Regular.ttf")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${font_file}")
  file(READ "${font_file}" font_bytes HEX)
  string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," font_bytes "${font_bytes}")
  string(REPEAT "0x[0-9a-f][0-9a-f]," 12 font_row)
  string(REGEX REPLACE "(${font_row})" "\\1\n" font_bytes "${font_bytes}")
  file(CONFIGURE OUTPUT jetbrains_mono.inc CONTENT "@font_bytes@\n" @ONLY)
  target_include_directories(cfd_visualizer PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
  target_link_libraries(cfd_visualizer PRIVATE cfd_core raylib)
endif()

# Единые предупреждения и UTF-8 применяются также к тестовым и проверочным исходникам.
foreach(target IN ITEMS cfd_core CFD-Solvers-Boundary cfd_tests cfd_benchmarks cfd_visualizer cfd_flow_tests)
  if(MSVC AND TARGET ${target})
    target_compile_options(${target} PRIVATE /W4 /permissive- /utf-8)
  endif()
endforeach()
