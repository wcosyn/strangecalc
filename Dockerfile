# strangecalc calculator: RPR-2007/2011 and VR-2014 kaon and pion production models.
#   docker build -t strangecalc .
#   docker run --rm strangecalc strangeCalculator type=photo iso=1 model=rpr-2011 obs=totcs \
#       ang-diff=Omega elec-norm=0 energy-var=wlab,1.5,2.0,steps:3
ARG ROOT_IMAGE=rootproject/root:6.34.00-ubuntu24.04

FROM ${ROOT_IMAGE} AS build
RUN apt-get update \
 && apt-get install -y --no-install-recommends cmake ninja-build g++ libgsl-dev python3 \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY CMakeLists.txt ./
COPY strangecalc-wrapper strangecalc-wrapper
COPY website/strangecalc-site website/strangecalc-site
COPY reference reference
RUN cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/strangecalc \
 && cmake --build build \
 && ctest --test-dir build -j4 --output-on-failure \
 && cmake --install build

FROM ${ROOT_IMAGE}
# runtime GSL (package name differs between Ubuntu releases, so take it from the -dev package)
RUN apt-get update && apt-get install -y --no-install-recommends libgsl-dev \
 && rm -rf /var/lib/apt/lists/*
COPY --from=build /opt/strangecalc /opt/strangecalc
ENV PATH=/opt/strangecalc/bin:$PATH \
    LD_LIBRARY_PATH=/opt/strangecalc/lib \
    STRANGECALC_DATA=/opt/strangecalc/share/strangecalc-wrapper
# unprivileged user: the calculator needs no write access
RUN useradd --create-home calc
USER calc
CMD ["strangeCalculator"]
