Installation
============

BioKIT requires Python 3.12 or newer. The PyPI package is
``jlsteenwyk-biokit`` and the installed command is ``biokit``.
Choose one of the following installation methods.

Install from PyPI
-----------------

Create a virtual environment and install BioKIT into it.

.. code-block:: shell

   python -m venv .venv
   source .venv/bin/activate
   python -m pip install jlsteenwyk-biokit

The activation command shown is for macOS and Linux. In Windows PowerShell
use ``.\.venv\Scripts\Activate.ps1``. Keep the environment active while using
BioKIT. Run ``deactivate`` when you finish.

Install in a conda environment
------------------------------

.. code-block:: shell

   conda create -n biokit python=3.12 pip
   conda activate biokit
   python -m pip install jlsteenwyk-biokit

Install from source
-------------------

.. code-block:: shell

   git clone https://github.com/JLSteenwyk/BioKIT.git
   cd BioKIT
   python -m venv .venv
   source .venv/bin/activate
   python -m pip install .

Run your first analysis
-----------------------

Check the installed version, list the available commands, and inspect the
arguments for a single command.

.. code-block:: shell

   biokit version
   biokit --help
   biokit n50 --help

Try the :ref:`Quick Start <biokit-quick-start>` to calculate N50 from
a downloadable assembly, or :doc:`choose a tutorial </tutorials/index>`
for your data type. For coding sequences, start with the
:doc:`codon command guide </codon-guide>`.
