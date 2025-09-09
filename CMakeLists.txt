cmake_minimum_required(VERSION 3.22)
project(cssr_rtklib_urban)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_FLAGS "-fpermissive")
if ("${CMAKE_BUILD_TYPE}" STREQUAL "Release")
    if (IS_ARM)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -mfpu=neon -march=armv7-a")
    else ()
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -mmmx -msse -msse -msse2 -msse3 -mssse3")
    endif ()
    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS} -O3 -fsee -fomit-frame-pointer -fno-signed-zeros -fno-math-errno -funroll-loops")
endif()

# Add third-party libraries
# Eigen
#find_package(Eigen3 REQUIRED)
# Opencv
#find_package(OpenCV 4 REQUIRED)
# Yaml-cpp
#find_package(yaml-cpp REQUIRED)
# Glog
#find_package(glog REQUIRED)
# Ceres-solver
#find_package(Ceres REQUIRED)
#GTSAM
find_package(GTSAM REQUIRED)

include_directories(
#        ${EIGEN3_INCLUDE_DIRS}
        ${GTSAM_INCLUDE_DIR}
        include
)

add_executable(cssr_rtklib_urban main.cpp
        include/rtklib.h
        src/convgpx.c
        src/convkml.c
        src/datum.c
        src/download.c
        src/ephemeris.c
        src/geoid.c
        src/gis.c
        src/ionex.c
        src/lambda.c
        src/options.c
        src/pntpos.c
        src/postpos.c
        src/ppp.c
        src/ppp_ar.c
        src/preceph.c
        src/rinex.c
        src/rtcm.c
        src/rtcm2.c
        src/rtcm3.c
        src/rtcm3e.c
        src/rtkcmn.c
        src/rtkpos.c
        src/sbas.c
        src/solution.c
        src/tides.c
        src/tle.c
        src/hascssr.c
        include/gflib.h
        src/gflib.c
        src/mdccssr.c
        src/bdscssr.c
        src/cssrcmn.c
        src/ppprtk.c
        src/ppp_corr.c
        src/quaternion.c
        src/fde.c
        src/ppp_ar_dev.c
        src/ppp_ar_dev2.c
        src/mdccssrf.c
        src/mdciono.c
        src/ppp_iono.c
)

target_link_libraries(${PROJECT_NAME}
        PRIVATE gtsam
#        ${CERES_LIBRARIES}
#        glog
)
