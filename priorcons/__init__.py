"""
PriorCons: prior-guided integration of viral consensus sequences.

Author: Germán Vallejo Palma
Developed at: Instituto de Salud Carlos III - National Centre of Microbiology
"""
import logging

__version__ = "0.2.0"
__author__ = "Germán Vallejo Palma"
__email__ = "german.vallejo@isciii.es"

# Library use stays silent unless the command line (or the caller) configures logging.
logging.getLogger(__name__).addHandler(logging.NullHandler())
