# Tests based on given numbers in paper (Section 3.1 or Appendix C) if these fail then rs_code implementation 
# would fail too so these tests are crucial for verifying the correctness of the implementation

import pytest
from src.gf8 import gf8_add, gf8_multiply, build_power_table, power, POWER_TABLE

class TestAddition: