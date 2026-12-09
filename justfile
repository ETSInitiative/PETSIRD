set shell := ['bash', '-ceuo', 'pipefail']

cmake_install_prefix := "$CONDA_PREFIX"
cmake_build_type := "Release"
cmake_source_dir := "cpp"
cmake_build_dir := "cpp/build"
cmake_use_hdf5 := ""
# only main project declares USE_HDF5 (not cpp/example)
cmake_use_hdf5_flag := if cmake_use_hdf5 == "" { "" } else { "-DUSE_HDF5:BOOL=" + cmake_use_hdf5 }

@default: build

@help:
    echo 'Usage: "just [cmake_install_prefix=<CMAKE_INSTALL_PREFIX>] [cmake_build_dir=<BUILD_DIR>] [cmake_build_type=Release]"'
    echo 'The variables will be passed to CMake for the C++ build.'
    echo 'Defaults:'
    echo "  cmake_install_prefix=\$CONDA_PREFIX (which is currently set to \"$CONDA_PREFIX\")"
    echo '  cmake_build_type=Release'
    echo '  cmake_build_dir=cpp/build (this is relative to the PETSIRD folder)'
    echo 'Run "just --summary" for possible recipes (default recipe is "build")'

@configure: generate
    cmake -GNinja -S {{cmake_source_dir}} -B {{cmake_build_dir}} \
      -DCMAKE_BUILD_TYPE={{cmake_build_type}} \
      -DCMAKE_INSTALL_PREFIX:PATH={{cmake_install_prefix}} {{cmake_use_hdf5_flag}}

@ensure-configured:
    # Need to repeat variables here, as we do another call to "just"
    if [ ! -f {{cmake_build_dir}}/CMakeCache.txt ]; then \
      just cmake_install_prefix={{cmake_install_prefix}} \
        cmake_build_type={{cmake_build_type}} cmake_build_dir={{cmake_build_dir}} \
        cmake_source_dir={{cmake_source_dir}} cmake_use_hdf5={{cmake_use_hdf5}} configure; \
    fi

@generate:
    cd model && yardl generate

@build-cpp: generate ensure-configured
    cd {{cmake_build_dir}} && \
    cmake --build . --config {{cmake_build_type}} && \
    cmake --install .

@build-python: generate
    python -m pip install --editable ./python

@build: build-cpp build-python

@run: run-cpp-python

@run-cpp: build-cpp
    cd {{cmake_build_dir}}/helpers && \
    echo "================= Running HDF5 output "================= && \
    ./petsird_generator --hdf5 testdata.petsirdhdf5 && \
    ./petsird_analysis testdata.petsirdhdf5 && \
    echo ""================= Running with binary output "=================" && \
    ./petsird_generator --binary testdata.petsirdbin && \
    ./petsird_analysis testdata.petsirdbin

@run-python: build-python
    echo ""================= Running Python with binary output "=================" && \
    python -m petsird.helpers.generator | python -m petsird.helpers.analysis

@run-cpp-python: run-python run-cpp
    cd {{cmake_build_dir}}/helpers && \
    echo ""================= Running Python analysis with C++ binary output "=================" && \
    python -m petsird.helpers.analysis -i testdata.petsirdbin && \
    echo ""================= Running C++ analysis with Python binary output "=================" && \
    python -m petsird.helpers.generator > testdata_python.petsirdbin && \
    ./petsird_analysis testdata_python.petsirdbin
