FROM ubuntu:20.04

LABEL maintainer="wzhou@broadinstitute.org"

ENV LC_ALL C.UTF-8
ENV LANG C.UTF-8
ENV OMP_NUM_THREADS=1
# Force step_2 to use 1 single thread. More threads are ineffective
ENV PIXI_NO_PATH_UPDATE=1

RUN apt-get update -qq && \
    apt-get -y install curl time unzip \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY . .

RUN curl -fsSL https://pixi.sh/install.sh | sh && \
    mv /root/.pixi/bin/pixi /bin && \
    pixi install && \
    rm -rf /root/.cache && \
    pixi run Rscript -e 'install.packages("lintools", repos="https://cloud.r-project.org")'


RUN curl -L https://github.com/chrchang/plink-ng/archive/refs/tags/v2.0.0-a.6.16.tar.gz | tar -zx && \
    mv plink-ng-2.0.0-a.6.16 plink-ng && \
    pixi run x86_64-conda-linux-gnu-cc -std=c++14 -fPIC -O3 -I.pixi/envs/default/include -L.pixi/envs/default/lib -o libplink2_includes.a plink-ng/2.0/include/*.cc -shared -lz -lzstd -lpthread -lm -ldeflate && \
    mv libplink2_includes.a .pixi/envs/default/lib

RUN pixi run R CMD INSTALL .

RUN curl -fL https://s3.amazonaws.com/plink2-assets/alpha6/plink2_linux_x86_64_20260228.zip -o plink2.zip && \
    unzip plink2.zip plink2 -d /usr/local/bin/ && \
    chmod a+x /usr/local/bin/plink2 && \
    rm plink2.zip && \
    plink2 --version

RUN cd extdata && \
    chmod a+x step1_fitNULLGLMM.R step2_SPAtests.R step3_LDmat.R createSparseGRM.R run_RareEffect.R calculate_RareEffect_PRS.R && \
    mv step1_fitNULLGLMM.R step2_SPAtests.R step3_LDmat.R createSparseGRM.R run_RareEffect.R calculate_RareEffect_PRS.R /usr/local/bin/ && \
    createSparseGRM.R --help && \
    step1_fitNULLGLMM.R --help && \
    step2_SPAtests.R --help && \
    step3_LDmat.R --help && \
    run_RareEffect.R --help && \
    calculate_RareEffect_PRS.R --help
