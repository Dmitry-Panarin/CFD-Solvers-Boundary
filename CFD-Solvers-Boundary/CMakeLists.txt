# CMakeList.txt: проект CMake для CFD-Solvers-Boundary; включите исходный код и определения,
# укажите здесь логику для конкретного проекта.
#

# Добавьте источник в исполняемый файл этого проекта.
add_executable (CFD-Solvers-Boundary
  "CFD-Solvers-Boundary.cpp"
  "CFD-Solvers-Boundary.h"
  "numerics/rk4.hpp"
  "boundary_layer/blasius.hpp"
  "boundary_layer/blasius.cpp"
)

if (MSVC)
  target_compile_options(CFD-Solvers-Boundary PRIVATE /W4 /permissive-)
endif()

# TODO: Добавьте тесты и целевые объекты, если это необходимо.
