#!/bin/bash
set -e
cd ~/gemma
. venv/bin/activate
ZIG="$(python -c 'import ziglang,os;print(os.path.join(os.path.dirname(ziglang.__file__),"zig"))')"
mkdir -p tc
cat > tc/cc <<EOF
#!/bin/bash
exec "$ZIG" cc -target aarch64-linux-musl -mcpu=cortex_a53 "\$@"
EOF
cat > tc/cxx <<EOF
#!/bin/bash
exec "$ZIG" c++ -target aarch64-linux-musl -mcpu=cortex_a53 "\$@"
EOF
cat > tc/ar <<EOF
#!/bin/bash
exec "$ZIG" ar "\$@"
EOF
cat > tc/ranlib <<EOF
#!/bin/bash
exec "$ZIG" ranlib "\$@"
EOF
chmod +x tc/*
cd llama.cpp

cmake -S . -B build-pi -DCMAKE_C_FLAGS=-g0 -DCMAKE_CXX_FLAGS=-g0 -G Ninja \
  -DCMAKE_SYSTEM_NAME=Linux -DCMAKE_SYSTEM_PROCESSOR=aarch64 \
  -DCMAKE_C_COMPILER=$HOME/gemma/tc/cc -DCMAKE_CXX_COMPILER=$HOME/gemma/tc/cxx \
  -DCMAKE_AR=$HOME/gemma/tc/ar -DCMAKE_RANLIB=$HOME/gemma/tc/ranlib \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF \
  "-DCMAKE_EXE_LINKER_FLAGS=-static -s" \
  -DGGML_OPENMP=OFF -DGGML_NATIVE=OFF \
  -DLLAMA_CURL=OFF -DLLAMA_BUILD_TESTS=OFF -DLLAMA_BUILD_SERVER=OFF > ../cmake.log 2>&1 || { tail -30 ../cmake.log; exit 1; }
cmake --build build-pi --target llama-completion llama-bench llama-simple -j 4 > ../build.log 2>&1 || { grep -m5 -i error ../build.log; tail -20 ../build.log; exit 1; }
ls -la build-pi/bin/
file build-pi/bin/llama-bench || true
