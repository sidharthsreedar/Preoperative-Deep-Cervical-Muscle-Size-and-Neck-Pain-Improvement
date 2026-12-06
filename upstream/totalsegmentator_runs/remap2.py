import os, gzip, struct, numpy as np

trasag_dir  = r"C:\Users\Sidharth Sreedar\OneDrive\Desktop\TRASAG\sag_segs_total_mr"
img_dir_src = r"C:\Users\Sidharth Sreedar\OneDrive\Desktop\TRASAG"
output_dir  = r"C:\Users\Sidharth Sreedar\OneDrive\Desktop\CervAI-X-main\dataset\target_folder"
pred_dir    = os.path.join(output_dir, "pred")
img_dir     = os.path.join(output_dir, "img")
os.makedirs(pred_dir, exist_ok=True)
os.makedirs(img_dir,  exist_ok=True)

# total_mr label mapping -> CervAI-X
# 19=vertebrae->1, 20=discs->2, 21=cord->3
REMAP = {19: 1, 20: 2, 21: 3}

def read_nifti(path):
    with gzip.open(path, 'rb') as f:
        raw = f.read()
    ndim = struct.unpack_from('<h', raw, 40)[0]
    dims = struct.unpack_from('<8h', raw, 40)
    dtype_code = struct.unpack_from('<h', raw, 70)[0]
    vox_offset = max(int(struct.unpack_from('<f', raw, 108)[0]), 352)
    shape = tuple(int(d) for d in dims[1:ndim+1])
    dt = {2:np.uint8,4:np.int16,8:np.int32,16:np.float32,512:np.uint16,256:np.int8}.get(dtype_code,np.int16)
    data = np.frombuffer(raw[vox_offset:], dtype=dt).reshape(shape, order='F')
    return raw[:vox_offset], data

def write_nifti(hdr, data, path):
    hdr = bytearray(hdr)
    struct.pack_into('<h', hdr, 70, 2)   # uint8
    struct.pack_into('<h', hdr, 72, 8)   # bitpix
    struct.pack_into('<f', hdr, 108, 352.0)
    hdr_padded = bytes(hdr).ljust(352, b'\x00')
    with gzip.open(path, 'wb', compresslevel=5) as f:
        f.write(hdr_padded)
        f.write(data.astype(np.uint8).flatten(order='F').tobytes())

files = sorted([f for f in os.listdir(trasag_dir) if f.endswith('_sag_seg.nii.gz')])
print(f"Remapping {len(files)} files...")
done = 0
for fname in files:
    pid = int(fname.replace('_sag_seg.nii.gz',''))
    out_name = f"{pid:04d}.nii.gz"
    hdr, data = read_nifti(os.path.join(trasag_dir, fname))
    remapped = np.zeros(data.shape, dtype=np.uint8)
    for src, dst in REMAP.items():
        remapped[data == src] = dst
    nv = int(np.sum(remapped==1))
    nd = int(np.sum(remapped==2))
    nc = int(np.sum(remapped==3))
    write_nifti(hdr, remapped, os.path.join(pred_dir, out_name))
    # Copy sagittal image to img/
    import shutil
    sag_img = os.path.join(img_dir_src, f"{pid}(1).nii.gz")
    if os.path.exists(sag_img):
        shutil.copy2(sag_img, os.path.join(img_dir, out_name))
    done += 1
    if done % 25 == 0:
        print(f"  {done}/{len(files)} done")
    if nv == 0 or nd == 0:
        print(f"  WARN {pid}: vert={nv} disc={nd} cord={nc}")

print(f"Done. {done} files remapped.")
