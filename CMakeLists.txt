# CMakeList.txt: файл проекта CMake верхнего уровня; проведите глобальную конфигурацию
# и включите сюда подпроекты.
#
cmake_minimum_required (VERSION 3.21)

# Включение горячей перезагрузки для компиляторов MSVC, если поддерживается.
if (POLICY CMP0141)
  cmake_policy(SET CMP0141 NEW)
  set(CMAKE_MSVC_DEBUG_INFORMATION_FORMAT "$<IF:$<AND:$<C_COMPILER_ID:MSVC>,$<CXX_COMPILER_ID:MSVC>>,$<$<CONFIG:Debug,RelWithDebInfo>:EditAndContinue>,$<$<CONFIG:Debug,RelWithDebInfo>:ProgramDatabase>>")
endif()

project ("CFD-Solvers-Boundary" VERSION 0.3.0)
set(CFD_VERSION_PRERELEASE "alpha.1")
set(CFD_VERSION "${PROJECT_VERSION}")
if(CFD_VERSION_PRERELEASE)
  string(APPEND CFD_VERSION "-${CFD_VERSION_PRERELEASE}")
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(CTest)
option(CFD_BUILD_VISUALIZER "Build the raylib boundary-layer laboratory" OFF)

# Включите подпроекты.
add_subdirectory ("CFD-Solvers-Boundary")
