"""兼容入口：计数器以 run_c.CallBudget 为准。"""
from run_c import BudgetExceeded, CallBudget

__all__ = ["BudgetExceeded", "CallBudget"]
