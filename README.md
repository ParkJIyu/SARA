# 1. Olex2 Installation and Setting
## Installation
1. Open your web browser.  
2. Go to the official Olex2 installation guide at:  
   https://www.olexsys.org/olex2/docs/getting-started/installing-olex2/  
3. Follow the platform-specific instructions provided on that page.  
4. Verify the installation by launching Olex2 from your applications menu or command line.

## Setting
### 1) Shelx (for Academic Users)
1. Open your web browser and go to:  
   https://shelx.uni-goettingen.de/download.php
2. On the left-hand menu, click **Registration** and complete the sign-up process.
3. After registration, click **Downloads** and navigate to the **win64** directory. Download the following executables:  
   - anode  
   - ciftab  
   - pdb2ins  
   - pdb2insGUI  
   - shelxc  
   - shelxd  
   - shelxe  
   - shelxe2019  
   - shelxl  
   - shelxs  
   - shelxt  
   - shredcif
4. Launch Olex2 and go to **Home → Settings**.
5. In the **PATH** field at the bottom, add the directory where you saved the executables from step 3.
6. Restart Olex2 to apply the changes.

## 2) SARA Requirements
Use the Olex2 command-line interface to install the required Python packages in the following order:
```
spy.pip pandas
spy.pip rdkit-pypi
spy.pip beautifulsoup4
```

# 2. SARA Installtion and Setting
## Installation
1. Open the Olex2 command-line interface and run:
   '''
   spy.pt.make_new_plugin(SARA)
   '''
   This creates a folder named `plugin-SARA` under: <OLEX2_INSTALL_DIR>/util/pyUtil/PluginLib/
2. Populate the newly created `plugin-SARA` folder by either cloning your repo or copying in the following five files:  
   - AutoRUtils.py  
   - CommonUtils.py  
   - DDOptUtils.py  
   - SARA.py  
   - sara.htm

3. Restart Olex2.
4. If “SARA” does not appear under the **Tools** tab:  
   a. Open the file `h3-SARA-extra.htm` inside the `plugin-SARA` folder.  
   b. Locate every `onclick` attribute and update its path to point to the directory where `SARA.py` resides.  
   c. Save the changes and restart Olex2 again.

# 3. Start to Use SARA
## Automated Refinement
1. Obtain the initial solution  
   - In Olex2, go to **Work → Solve**.
2. Perform an initial refinement  
   - In Olex2, go to **Work → Refine** and click it once.  
   - This step must produce a file named `<crystal_name>_crystal_data.htm` inside your `plugin-SARA` folder. If that file is missing, the plugin will not launch.  
   - (Note: A utility to auto-generate this HTM file will be added in a future release.)
3. Reload the plugin  
   - In Olex2, open the **Tools** tab, select **SARA**, then click **Reload Plugin**.
4. Enter refinement parameters  
   - Z′ value  
   - Chemical formula (append “1” if there is only one formula unit).  
     Example:  
     • For ethanol, enter `C2H6O1` (not just `C2H6O`).
5. Start the refinement  
   - Click **Start Refinement**.  
   - (Optional) Check **Ignore Q Peaks** if you do not wish to receive feedback on Q‐peak detection.
## Automated DFIX & DANG Parameter Optimization
1. Generate bond‐length and bond‐angle statistics using CCDC’s Mogul, and export the results as a CSV file.  
2. In the SARA plugin, click **Select Folder** and choose the directory containing your CSV file.  
3. Enter a value for **Max Optimization Cycles**.  
4. Click **Start Restraint Optimization** to begin the process.
5. <img width="1280" height="720" alt="슬라이드1" src="https://github.com/user-attachments/assets/7975c39c-b1e4-4993-b0fe-e95305604b35" />

