# The official GNINA 1.3.3 CUDA 12.8 binary needs glibc >= 2.35; Ubuntu 22.04
# supplies it, while the host intentionally remains on glibc 2.34.
FROM nvidia/cuda:12.8.1-cudnn-runtime-ubuntu22.04

COPY gnina.cuda12.8.static /usr/local/bin/gnina
RUN chmod 0755 /usr/local/bin/gnina

ENTRYPOINT ["/usr/local/bin/gnina"]
