# Build ihsnpeaks FP16+FP32 Vulkan offload archive (libihsnpeaks_vk.a).
# - FOREIGN_BRIDGE=1 (default on static Linux): builds libihsnpeaks_vk.so + vk_glibc_stub.elf
#   against glibc (via GLIBC_CC) and embeds them via .incbin alongside vk_foreign_bridge.o.
# - FOREIGN_BRIDGE=0 (macOS / dynamic Linux): compiles the C23 engine directly into libihsnpeaks_vk.a.

CC              ?= cc
AR              ?= ar
STRIP           ?= strip
PYTHON          ?= python3
FOREIGN_BRIDGE  ?= 1
GLIBC_CC        ?= $(CC)
GLIBC_STRIP     ?= $(STRIP)

SELF_DIR        := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))
BUILD_DIR       ?= $(SELF_DIR)/../../build/native/system/offload
GEN_DIR         := $(BUILD_DIR)/gen
OBJ_DIR         := $(BUILD_DIR)/obj
SO_OBJ_DIR      := $(BUILD_DIR)/so_obj

PSWF_HDR        := $(GEN_DIR)/nufft/pswf_coeffs.h
SPV_HDR         := $(GEN_DIR)/shaders_spv.h
SPV_SRC         := $(GEN_DIR)/shaders_spv.c
CODEGEN_SCRIPTS := $(wildcard $(SELF_DIR)/codegen/*.py) $(SELF_DIR)/codegen/pswf_coeffs_src.hpp

ENGINE_SRCS := \
	common/vk_loader.c \
	common/vk_device.c \
	common/vk_context.c \
	bitrev/vk_bitrev.c \
	fft/vk_dif.c \
	nufft/vk_nufft1.c \
	periodogram/vk_subgrid.c \
	linalg/vk_levinson.c \
	periodogram/vk_peakscan.c \
	periodogram/vk_eval.c \
	periodogram/vk_engine.c

ENGINE_HDRS := $(wildcard $(SELF_DIR)/common/*.h $(SELF_DIR)/bitrev/*.h $(SELF_DIR)/fft/*.h $(SELF_DIR)/nufft/*.h $(SELF_DIR)/periodogram/*.h $(SELF_DIR)/linalg/*.h)

VK_HDR_INC    := $(if $(wildcard /opt/vulkan-headers/include/vulkan/vulkan.h),-I/opt/vulkan-headers/include,)
ENGINE_CFLAGS := -O3 -std=gnu23 -D_GNU_SOURCE -Wall -Wextra -Wno-unused-function -fno-math-errno -fno-trapping-math -ffp-contract=fast -ffunction-sections -fdata-sections -I$(SELF_DIR) -I$(GEN_DIR) $(VK_HDR_INC)
SPV_CFLAGS    := -Os -std=gnu23 -ffunction-sections -fdata-sections -fno-asynchronous-unwind-tables -I$(GEN_DIR)
BRIDGE_CFLAGS := -O3 -std=gnu11 -D_GNU_SOURCE -Wall -Wextra -ffunction-sections -fdata-sections -I$(SELF_DIR) $(VK_HDR_INC)

TARGET_LIB    := $(BUILD_DIR)/libihsnpeaks_vk.a

.PHONY: all clean shaders

all: $(TARGET_LIB)

shaders: $(PSWF_HDR) $(SPV_HDR) $(SPV_SRC)

$(PSWF_HDR): $(SELF_DIR)/codegen/pswf_tables.py $(SELF_DIR)/codegen/pswf_coeffs_src.hpp
	@mkdir -p $(dir $@)
	$(PYTHON) $(SELF_DIR)/codegen/pswf_tables.py --out $@

$(SPV_SRC): $(CODEGEN_SCRIPTS)
	@mkdir -p $(GEN_DIR)
	$(PYTHON) $(SELF_DIR)/codegen/compile_shaders.py --out-dir $(GEN_DIR)

$(SPV_HDR): $(SPV_SRC)
	@test -f $@ || $(PYTHON) $(SELF_DIR)/codegen/compile_shaders.py --out-dir $(GEN_DIR)

ifeq ($(FOREIGN_BRIDGE),1)

SO_SRCS     := $(ENGINE_SRCS) impl.c
SO_OBJS     := $(patsubst %.c,$(SO_OBJ_DIR)/%.o,$(SO_SRCS))
SO_SPV_OBJ  := $(SO_OBJ_DIR)/shaders_spv.o
ENGINE_SO   := $(BUILD_DIR)/libihsnpeaks_vk.so
STUB_ELF    := $(BUILD_DIR)/vk_glibc_stub.elf
BLOB_ASM    := $(BUILD_DIR)/vk_blobs.S
BLOB_OBJ    := $(OBJ_DIR)/vk_blobs.o
BRIDGE_OBJ  := $(OBJ_DIR)/vk_foreign_bridge.o

$(SO_SPV_OBJ): $(SPV_SRC) $(SPV_HDR)
	@mkdir -p $(dir $@)
	$(GLIBC_CC) $(SPV_CFLAGS) -fPIC -fvisibility=hidden -c $< -o $@

$(SO_OBJ_DIR)/%.o: $(SELF_DIR)/%.c $(ENGINE_HDRS) $(SPV_HDR) $(PSWF_HDR)
	@mkdir -p $(dir $@)
	$(GLIBC_CC) $(ENGINE_CFLAGS) -fPIC -fvisibility=hidden -c $< -o $@

$(ENGINE_SO): $(SO_OBJS) $(SO_SPV_OBJ) $(SELF_DIR)/tls_vulkan.map
	@mkdir -p $(dir $@)
	$(GLIBC_CC) $(SO_OBJS) $(SO_SPV_OBJ) -shared -Wl,--version-script=$(SELF_DIR)/tls_vulkan.map -Wl,--gc-sections -Wl,-O1 -Wl,--as-needed -ldl -lm -lpthread -o $@
	$(GLIBC_STRIP) -s $@

$(STUB_ELF): $(SELF_DIR)/common/vk_glibc_stub.c $(SELF_DIR)/common/vk_bridge_abi.h $(SELF_DIR)/periodogram/vk_engine.h
	@mkdir -p $(dir $@)
	$(GLIBC_CC) -O2 -std=gnu11 -D_GNU_SOURCE -Wall -Wextra -fPIE -pie -I$(SELF_DIR) -Wl,--gc-sections $< -ldl -lpthread -o $@
	$(GLIBC_STRIP) -s $@

$(BLOB_ASM): $(STUB_ELF) $(ENGINE_SO) $(SELF_DIR)/codegen/embed_blob.py
	$(PYTHON) $(SELF_DIR)/codegen/embed_blob.py --stub $(STUB_ELF) --engine $(ENGINE_SO) --out $@

$(BLOB_OBJ): $(BLOB_ASM)
	@mkdir -p $(dir $@)
	$(CC) -c $< -o $@

$(BRIDGE_OBJ): $(SELF_DIR)/common/vk_foreign_bridge.c $(SELF_DIR)/common/vk_foreign_bridge.h $(SELF_DIR)/common/vk_bridge_abi.h $(SELF_DIR)/periodogram/vk_engine.h
	@mkdir -p $(dir $@)
	$(CC) $(BRIDGE_CFLAGS) -DIHSNPEAKS_VK_FOREIGN_BRIDGE=1 -c $< -o $@

$(TARGET_LIB): $(BRIDGE_OBJ) $(BLOB_OBJ)
	@mkdir -p $(dir $@)
	rm -f $@
	$(AR) rcs $@ $(BRIDGE_OBJ) $(BLOB_OBJ)

else

DIRECT_OBJS := $(patsubst %.c,$(OBJ_DIR)/%.o,$(ENGINE_SRCS))
DIRECT_SPV  := $(OBJ_DIR)/shaders_spv.o
BRIDGE_OBJ  := $(OBJ_DIR)/vk_foreign_bridge.o

$(DIRECT_SPV): $(SPV_SRC) $(SPV_HDR)
	@mkdir -p $(dir $@)
	$(CC) $(SPV_CFLAGS) -c $< -o $@

$(OBJ_DIR)/%.o: $(SELF_DIR)/%.c $(ENGINE_HDRS) $(SPV_HDR) $(PSWF_HDR)
	@mkdir -p $(dir $@)
	$(CC) $(ENGINE_CFLAGS) -c $< -o $@

$(BRIDGE_OBJ): $(SELF_DIR)/common/vk_foreign_bridge.c $(SELF_DIR)/common/vk_foreign_bridge.h $(SELF_DIR)/common/vk_bridge_abi.h $(SELF_DIR)/periodogram/vk_engine.h
	@mkdir -p $(dir $@)
	$(CC) $(BRIDGE_CFLAGS) -DIHSNPEAKS_VK_FOREIGN_BRIDGE=0 -c $< -o $@

$(TARGET_LIB): $(DIRECT_OBJS) $(DIRECT_SPV) $(BRIDGE_OBJ)
	@mkdir -p $(dir $@)
	rm -f $@
	$(AR) rcs $@ $(DIRECT_OBJS) $(DIRECT_SPV) $(BRIDGE_OBJ)

endif

clean:
	rm -rf $(BUILD_DIR)
