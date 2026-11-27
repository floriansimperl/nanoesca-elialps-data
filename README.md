# PEEM Data Converter
This repository contains all the necessary scripts and some example data to convert measured data from the NanoESCA endstation at the ELI-ALPS beamline in Szeged, Hungary into standardised and machine-readable data following FAIR - findable, accessible, interoperable, reuseable - principles. The data structure follows the NeXus standard defined by the FAIRmat consortium for a variety of microscopy and spectroscopy applications (https://fairmat-nfdi.github.io/nexus_definitions/). 

This repository is part of the published research paper https://doi.org/10.1016/j.carbon.2026.122301 and the corresponding data stored at https://doi.org/10.48436/v573m-dsx73.   

## Install
```console
 >curl -LsSf https://astral.sh/uv/install.sh | sh.
 ```
```console
 >brew install uv
 ```
 ```console
 >wget -qO- https://astral.sh/uv/install.sh | sh
 ```
 ```console
 >pip install uv
 ```
# LEEM Data Analysis Scripts

## Install
```console
 >curl -LsSf https://astral.sh/uv/install.sh | sh.
 ```
```console
 >brew install uv
 ```
 ```console
 >wget -qO- https://astral.sh/uv/install.sh | sh
 ```
 ```console
 >pip install uv
 ```
# LEEM Data Analysis Scripts

## Install
```console
 >curl -LsSf https://astral.sh/uv/install.sh | sh.
 ```
```console
 >brew install uv
 ```
 ```console
 >wget -qO- https://astral.sh/uv/install.sh | sh
 ```
 ```console
 >pip install uv
 ```
 and with powershell on Windows using *irm*
  ```console
 >powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
 ```

 Once, *uv* is available, it is possible to install all the necessary Python libraries and version by executing in the main directory of the folder where the **pyproject.toml** file lives the command
  ```console
 >uv sync
 ```
When running *uv sync* it performs the following steps:
1. Reads **.python-version** to determine which Python version to use (if configured)
2. Reads **pyproject.toml** to identify project dependencies and configurations (e.g. libraries and versions)
3. Creates **.venv/** in your project directory if it does not exist
4. Installs the dependencies specified in your project configurations
5. Updates **uv.lock** if necessary to reflect the resolved dependencies.

As usual, you can activate the environment by running
  ```console
 >source .venv/bin/activate
 ```

 You can install missing packages by running 
   ```console
 >uv add numpy
 ```
for example. This also adds the package to the *pyproject.toml* file. 

You can also run Python scripts using the Python version installed by uv by typing
  ```console
 >uv run EXAMPLE_SCRIPT.py
 ```

Just as a note here: We use Python 3.12.13.

## Contact person for this script
Florian Simperl

## License
See License folder