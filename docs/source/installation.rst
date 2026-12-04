============
Installation
============

FLUNED runs on Ubuntu, including Ubuntu on WSL2, and requires OpenFOAM v12. Both installation scripts compile the FLUNED solver and install the Python pre- and post-processors.

Base environment
----------------

This script installs OpenFOAM v12 with apt and the FLUNED Python tools with uv.

1. Download

   .. code-block:: bash

      wget https://raw.githubusercontent.com/marco-de-pietri/FLUNED-repository/refs/heads/main/installation-script/base-env-install/fluned-repo-install.sh

2. Make it executable

   .. code-block:: bash

      chmod +x fluned-repo-install.sh

3. Run the installer

   .. code-block:: bash

      ./fluned-repo-install.sh

4. Restart your shell or reload its startup file. For Bash, run

   .. code-block:: bash

      source ~/.bashrc

Spack environment
-----------------

This script installs OpenFOAM v12, Python 3.13 and pip in the ``fluned-spack`` Spack environment. It installs the FLUNED Python tools in editable mode from the repository checkout.

1. Download

   .. code-block:: bash

      wget https://raw.githubusercontent.com/marco-de-pietri/FLUNED-repository/refs/heads/main/installation-script/spack-env-install/fluned-repo-spack-install.sh

2. Make it executable

   .. code-block:: bash

      chmod +x fluned-repo-spack-install.sh

3. Run the installer

   .. code-block:: bash

      ./fluned-repo-spack-install.sh

4. Restart your shell or reload its startup file. For Bash, run

   .. code-block:: bash

      source ~/.bashrc

5. Activate the environment to use OpenFOAM 12

   .. code-block:: bash

      spack env activate fluned-spack
