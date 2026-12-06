import os, subprocess

trasag_dir   = r"C:\Users\Sidharth Sreedar\OneDrive\Desktop\TRASAG"
output_dir   = r"C:\Users\Sidharth Sreedar\OneDrive\Desktop\TRASAG\sag_segs"
ts_exe       = r"C:\Users\Sidharth Sreedar\OneDrive\Desktop\CervAI-X-main\.venv_research\Scripts\totalsegmentator.exe"
log_file     = r"C:\Users\Sidharth Sreedar\OneDrive\Desktop\totalseg_mr_log.txt"

os.makedirs(output_dir, exist_ok=True)

sag_files = []
for f in os.listdir(trasag_dir):
    if f.endswith("(1).nii.gz"):
        pid_str = f.replace("(1).nii.gz", "")
        try:
            sag_files.append((int(pid_str), f))
        except ValueError:
            pass
sag_files.sort()
print(f"Found {len(sag_files)} sagittal files")

done, skipped, failed = 0, 0, 0
with open(log_file, 'w') as log:
    for pid, fname in sag_files:
        in_path  = os.path.join(trasag_dir, fname)
        out_path = os.path.join(output_dir, f"{pid:04d}_sag_seg.nii.gz")
        if os.path.exists(out_path) and os.path.getsize(out_path) > 1000:
            skipped += 1
            continue
        print(f"  [{done+failed+1}/{len(sag_files)}] Patient {pid}...", end=" ", flush=True)
        cmd = [ts_exe, "-i", in_path, "-o", out_path, "-ta", "vertebrae_mr", "-ml", "-q", "-d", "gpu"]
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
            if result.returncode == 0:
                print("OK"); done += 1; log.write(f"OK {pid}\n")
            else:
                print(f"FAIL"); failed += 1; log.write(f"FAIL {pid}\n{result.stderr[:300]}\n")
        except Exception as e:
            print(f"ERROR: {e}"); failed += 1; log.write(f"ERROR {pid}: {e}\n")
        if (done+failed) % 10 == 0:
            print(f"  --- {done} done, {failed} failed, {skipped} skipped ---")

print(f"\nDone: {done}  Failed: {failed}  Skipped: {skipped}")
