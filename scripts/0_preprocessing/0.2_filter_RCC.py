#%%
import os
import re
from nilearn import image

# Directory
data_dir = os.path.join("../..", "data", "preprocessed")
output_dir = os.path.join("../..", "preprocessed", "filtered")
os.makedirs(output_dir, exist_ok=True)

# Regular expression pattern to match folder names in the format 'sub-xx'
pattern = re.compile(r"sub-(\d{2})")

# Extract all matching folder names and store them as a sorted list
subjects_list_short = sorted([
    match.group(1) for folder in os.listdir(data_dir) 
    if (match := pattern.match(folder))  # Using the walrus operator (Python 3.8+)
])


#%%
# filter para
# Example: 0.01 Hz = 100-second cutoff
high_pass = 0.01  
TR = 2.0
# Convert the high-pass frequency to a corresponding cutoff period (in seconds)
cutoff_period = 1 / high_pass

#%%
# Filtering
for sub_id in subjects_list_short:
    for run in range(1, 5):
        input_file = os.path.join(data_dir, f"sub-{sub_id}", f"sub-{sub_id}", "func",
                                  f"sub-{sub_id}_task-SIP_run-{run}_space-MNI152NLin6Asym_desc-preproc_bold.nii.gz")
        
        output_file = os.path.join(output_dir, f"sub-{sub_id}_task-SIP_run-{run}_space-MNI152NLin6Asym_desc-filtered_bold.nii.gz")

        # filter
        # Use nilearn's clean_img function to apply the high-pass filter
        filtered_img = image.clean_img(
            input_file,
            detrend=True,  # Optionally detrend your data
            standardize=False,  # Avoid standardization if you don't need it
            high_pass=high_pass,  # Set high-pass filter frequency (in Hz)
            t_r=TR  # Repetition time in seconds
        )
        
        filtered_img.to_filename(output_file)
        print(f"filtered: {output_file}")

print("Done!")