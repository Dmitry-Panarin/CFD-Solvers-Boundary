# Вычислительное ядро не зависит от приложения, проверок и экспериментов.
add_library(cfd_core STATIC
  "numerics/rk4.hpp"
  "boundary_layer/blasius.hpp"
  "boundary_layer/blasius.cpp"
  "io/csv_export.hpp"
  "io/csv_export.cpp"
)
target_include_directories(cfd_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_compile_features(cfd_core PUBLIC cxx_std_20)

add_executable(CFD-Solvers-Boundary "CFD-Solvers-Boundary.cpp" "CFD-Solvers-Boundary.h")
target_link_libraries(CFD-Solvers-Boundary PRIVATE cfd_core)

add_executable(cfd_benchmarks "${PROJECT_SOURCE_DIR}/benchmarks/blasius_benchmark.cpp")
target_link_libraries(cfd_benchmarks PRIVATE cfd_core)

if(BUILD_TESTING)
  add_executable(cfd_tests "${PROJECT_SOURCE_DIR}/tests/numerical_tests.cpp")
  target_link_libraries(cfd_tests PRIVATE cfd_core)
  foreach(group IN ITEMS rk4 blasius_rhs blasius_ivp blasius_shooting blasius_topfer csv_export)
    add_test(NAME ${group} COMMAND cfd_tests ${group})
  endforeach()
endif()

# Единые предупреждения и UTF-8 применяются также к тестовым и проверочным исходникам.
foreach(target IN ITEMS cfd_core CFD-Solvers-Boundary cfd_tests cfd_benchmarks)
  if(MSVC AND TARGET ${target})
    target_compile_options(${target} PRIVATE /W4 /permissive- /utf-8)
  endif()
endforeach()
