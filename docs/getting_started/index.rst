Installation
============

BioKIT requires Python 3.12 or newer. Choose one of the following methods,
then run ``biokit -h`` to see the available commands.

Install from PyPI
-----------------

Create a virtual environment and install BioKIT into it.

.. code-block:: shell

   python -m venv .venv
   source .venv/bin/activate
   python -m pip install jlsteenwyk-biokit

Keep the environment active while using BioKIT. Run ``deactivate`` when you
finish and ``source .venv/bin/activate`` to use it again.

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
   make install

Run your first analysis
-----------------------

Try the :ref:`Quick Start <biokit-quick-start>` to calculate N50 from an example
assembly. For help with a particular command, pass ``--help`` after its name.

.. code-block:: shell

   biokit n50 --help
