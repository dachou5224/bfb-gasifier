"""阶段 C 预计算计数。先检查再调用。求解手段：ADR 0068。"""


class BudgetExceeded(RuntimeError):
    """生产预计算或旁路次数将超限。"""


class CallBudget:
    def __init__(self, production_limit=40, bypass_limit=2):
        self.production_limit = int(production_limit)
        self.bypass_limit = int(bypass_limit)
        self.production = 0
        self.bypass = 0

    def note_production(self):
        if self.production >= self.production_limit:
            raise BudgetExceeded(f"生产预计算将超过 {self.production_limit} 次")
        self.production += 1
        return self.production

    def note_bypass(self):
        if self.bypass >= self.bypass_limit:
            raise BudgetExceeded(f"旁路预计算将超过 {self.bypass_limit} 次")
        self.bypass += 1
        return self.bypass
