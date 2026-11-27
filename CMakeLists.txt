cmake_minimum_required(VERSION 3.21)
project(SingleEegLib VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
include(GNUInstallDirs)

find_package(Threads REQUIRED)

option(SINGLE_EEG_BUILD_SHARED "Build SingleEeg as a shared library" ON)
option(SINGLE_EEG_ENABLE_INTERNAL_API "Enable advanced/internal Single EEG APIs" ON)
option(SINGLE_EEG_BUILD_EXAMPLE "Build a small Single EEG smoke test" OFF)
option(SINGLE_EEG_BUILD_VIEWER "Build the Qt Widgets viewer app (macOS, requires Qt5 or Qt6)" OFF)
set(SINGLE_EEG_QT_MAJOR "" CACHE STRING "Qt major version for the viewer: 5 or 6 (empty = auto detect)")

if(SINGLE_EEG_BUILD_SHARED)
    set(SINGLE_EEG_LIB_TYPE SHARED)
else()
    set(SINGLE_EEG_LIB_TYPE STATIC)
endif()

if(SINGLE_EEG_ENABLE_INTERNAL_API)
    set(SINGLE_EEG_INTERNAL_API_VALUE 1)
else()
    set(SINGLE_EEG_INTERNAL_API_VALUE 0)
endif()

set(SINGLE_EEG_SOURCES
    src/algorithms/eeg/Base_EEG_Index.cpp
    src/algorithms/eeg/SingleEEGPro.cpp
    src/algorithms/filter/ButtorWorthFilter.cpp
    src/algorithms/hrv/HRVIndex.cpp
    src/algorithms/hrv/HRVParamTable.cpp
    src/algorithms/hrv/HrvFrequencyDomain.cpp
    src/algorithms/hrv/HrvMentalPressure.cpp
    src/algorithms/hrv/HrvNonlinear.cpp
    src/algorithms/hrv/HrvPreprocessing.cpp
    src/algorithms/hrv/HrvStatisticsKernel.cpp
    src/algorithms/hrv/HrvTimeDomain.cpp
    src/algorithms/hrv/RrIntervalAnalyzer.cpp
    src/algorithms/ppg/PPGPulsePro.cpp
    src/algorithms/ppg/PulseMorphology.cpp
    src/algorithms/ppg/compatibility/PulseAnalysisBridge.cpp
    src/algorithms/ppg/legacy/LegacyOximetryProcessor.cpp
    src/algorithms/ppg/legacy/RealTimeAPPGGenerate.cpp
    src/algorithms/ppg/legacy/RealTimeBloodPressureComp.cpp
    src/algorithms/ppg/legacy/RealTimePPGIndexComp.cpp
    src/algorithms/quality/ppg/PpgSigQuality.cpp
    src/algorithms/spectral/FFTAlg.cpp
    src/core/numeric/OverlimitPro.cpp
    src/core/numeric/ProgressivePro.cpp
    src/core/numeric/ShareAlg.cpp
    src/core/numeric/VectorPro.cpp
    src/devices/eeg/single/SingleBrainPulseBle.cpp
    src/devices/eeg/single/SingleBrainPulseBleDeviceLib.cpp
    src/devices/eeg/single/SingleBrainPulseBleHandleApi.cpp
    src/third_party/iir/Biquad.cpp
    src/third_party/iir/Butterworth.cpp
    src/third_party/iir/Cascade.cpp
    src/third_party/iir/PoleFilter.cpp
)

add_library(SingleEeg ${SINGLE_EEG_LIB_TYPE} ${SINGLE_EEG_SOURCES})
add_library(SingleEeg::SingleEeg ALIAS SingleEeg)

target_include_directories(SingleEeg
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_compile_definitions(SingleEeg
    PUBLIC
        XYSHARE_BUILD=1
        WindowsLib=1
        XYSHARE_PPG_INTERNAL_API=${SINGLE_EEG_INTERNAL_API_VALUE}
        NOMINMAX
        _CRT_SECURE_NO_WARNINGS
)

if(MSVC)
    target_compile_options(SingleEeg PRIVATE /utf-8 /EHsc /bigobj /W3)
else()
    target_compile_options(SingleEeg PRIVATE -fvisibility=hidden -Wno-unused-result)
endif()

target_link_libraries(SingleEeg PUBLIC Threads::Threads)

if(APPLE)
    set_target_properties(SingleEeg PROPERTIES
        OUTPUT_NAME "SingleEeg"
        MACOSX_RPATH ON
        INSTALL_NAME_DIR "@rpath"
    )
    if(SINGLE_EEG_BUILD_SHARED)
        target_link_options(SingleEeg PRIVATE -Wl,-undefined,error)
    endif()
elseif(UNIX)
    target_link_libraries(SingleEeg PRIVATE m)
    if(SINGLE_EEG_BUILD_SHARED)
        target_link_options(SingleEeg PRIVATE -Wl,--no-undefined)
    endif()
endif()

install(TARGETS SingleEeg
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(DIRECTORY include/xyshare DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

if(SINGLE_EEG_BUILD_EXAMPLE)
    add_executable(SingleEegSmokeTest examples/SingleEegSmokeTest.cpp)
    target_link_libraries(SingleEegSmokeTest PRIVATE SingleEeg)
    if(APPLE)
        set_target_properties(SingleEegSmokeTest PROPERTIES BUILD_RPATH "@loader_path")
    endif()
endif()

if(SINGLE_EEG_BUILD_VIEWER AND APPLE)
    if(SINGLE_EEG_QT_MAJOR STREQUAL "5")
        find_package(Qt5 5.12 REQUIRED COMPONENTS Widgets)
        set(SINGLE_EEG_QT_NAMESPACE Qt5)
    elseif(SINGLE_EEG_QT_MAJOR STREQUAL "6")
        find_package(Qt6 6.2 REQUIRED COMPONENTS Widgets)
        set(SINGLE_EEG_QT_NAMESPACE Qt6)
    else()
        find_package(QT NAMES Qt6 Qt5 REQUIRED COMPONENTS Widgets)
        set(SINGLE_EEG_QT_NAMESPACE Qt${QT_VERSION_MAJOR})
    endif()
    set(CMAKE_AUTOMOC ON)

    add_executable(SingleEegViewer MACOSX_BUNDLE
        viewer/main.cpp
        viewer/mainwindow.cpp
        viewer/mainwindow.h
        viewer/waveformwidget.cpp
        viewer/waveformwidget.h
        viewer/singleeegapi.cpp
        viewer/singleeegapi.h
        viewer/framereader.cpp
        viewer/framereader.h
        viewer/simframebuilder.cpp
        viewer/simframebuilder.h
    )
    target_include_directories(SingleEegViewer PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${CMAKE_CURRENT_SOURCE_DIR}/viewer
    )
    target_link_libraries(SingleEegViewer PRIVATE ${SINGLE_EEG_QT_NAMESPACE}::Widgets)
    add_dependencies(SingleEegViewer SingleEeg)

    set_target_properties(SingleEegViewer PROPERTIES
        MACOSX_BUNDLE_GUI_IDENTIFIER com.xyshare.singleeeg.viewer
        MACOSX_BUNDLE_BUNDLE_VERSION ${PROJECT_VERSION}
        MACOSX_BUNDLE_SHORT_VERSION_STRING ${PROJECT_VERSION}
        BUILD_RPATH "@executable_path/../Frameworks"
        INSTALL_RPATH "@executable_path/../Frameworks"
    )

    add_custom_command(TARGET SingleEegViewer POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory "$<TARGET_FILE_DIR:SingleEegViewer>/../Frameworks"
        COMMAND ${CMAKE_COMMAND} -E copy_if_different "$<TARGET_FILE:SingleEeg>" "$<TARGET_FILE_DIR:SingleEegViewer>/../Frameworks/libSingleEeg.dylib"
    )

    get_target_property(SINGLE_EEG_QMAKE ${SINGLE_EEG_QT_NAMESPACE}::qmake IMPORTED_LOCATION)
    get_filename_component(SINGLE_EEG_QT_BIN_DIR "${SINGLE_EEG_QMAKE}" DIRECTORY)
    find_program(SINGLE_EEG_MACDEPLOYQT macdeployqt HINTS "${SINGLE_EEG_QT_BIN_DIR}")
    if(SINGLE_EEG_MACDEPLOYQT)
        add_custom_command(TARGET SingleEegViewer POST_BUILD
            COMMAND "${SINGLE_EEG_MACDEPLOYQT}" "$<TARGET_BUNDLE_DIR:SingleEegViewer>" -always-overwrite
        )
    endif()

    install(TARGETS SingleEegViewer BUNDLE DESTINATION .)
elseif(SINGLE_EEG_BUILD_VIEWER)
    message(WARNING "SINGLE_EEG_BUILD_VIEWER=ON but host is not macOS; viewer build skipped")
endif()
