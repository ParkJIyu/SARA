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
spy.pip beutifulsoap4
```

# 2. SARA Installtion and Setting
## Installation
1. Olex2 command line에 spy.pt.make_new_plugin(SARA)
