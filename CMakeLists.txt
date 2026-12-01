cmake_minimum_required(VERSION 3.10)
project(sdr C)

set(CMAKE_C_STANDARD 11)

find_library(SOAPY_SDR_LIB SoapySDR REQUIRED)
find_path(SOAPY_SDR_INCLUDE SoapySDR/Device.h REQUIRED)

# translating
add_executable(main main.c)
target_include_directories(main PRIVATE ${SOAPY_SDR_INCLUDE})
target_link_libraries(main PRIVATE ${SOAPY_SDR_LIB} m)

# recieving
add_executable(Rx Rx.c)
target_include_directories(Rx PRIVATE ${SOAPY_SDR_INCLUDE})
target_link_libraries(Rx PRIVATE ${SOAPY_SDR_LIB})
