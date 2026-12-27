"""Compact L-BFGS recurrence from Zhizhi-Codex, Sidon PR 26, cd62ffe."""
import torch

class History:
    """Each row is divided by sqrt(y.s). In chronological order,
    W = inv(I + strict_upper(S @ Y.T)). Store W in circular slot order.
    Dropping the oldest pair deletes its row and column in W. To append
    (s,y) the last off-diagonal column becomes -W @ (S @ y).
    """
    def __init__(self, x, m):
        self.s = x.new_zeros((m, x.numel()))
        self.y = torch.zeros_like(self.s)
        self.w = x.new_zeros((m, m))
        self.head = torch.zeros(1, dtype=torch.long, device=x.device)
        self.slots = torch.arange(m, device=x.device)

    def clear(self):
        for a in (self.s, self.y, self.w, self.head):
            a.zero_()

    def direction(self, p, pre):
        a = self.w @ (self.s @ p)
        q = pre(p - a @ self.y)
        return q + (self.w.T @ (a - self.y @ q)) @ self.s

    def push(self, s, y, sy, valid):
        j = self.head
        keep = self.slots != j
        w = self.w * keep[:, None] * keep[None, :]
        inv = sy.clamp_min(1e-60).rsqrt()
        sn, yn = s*inv, y*inv
        col = (~keep).to(s.dtype) - w @ (self.s @ yn)
        wn = w.index_copy(1, j, col[:, None])
        self.w.copy_(torch.where(valid, wn, self.w))
        for buf, row in ((self.s, sn), (self.y, yn)):
            old = buf.index_select(0, j)
            buf.index_copy_(0, j, torch.where(valid, row[None, :], old))
        j.copy_((j + valid.long()) % self.s.shape[0])


