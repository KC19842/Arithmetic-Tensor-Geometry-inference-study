"""Host-side, exact, bounded, per-model per-plan cache; no semantic guesses."""
from collections import OrderedDict

class Runner:
    def __init__(self, fn, capacity, device="cuda"):
        self.fn, self.capacity, self.device = fn, capacity, device
        self.clear()
    def clear(self):
        self.recent = OrderedDict()
        self.hits=self.misses=self.payload=0
    def __call__(self, x):
        # Caller guarantees a fixed, contiguous CPU FP32 batch shape and model.
        if self.capacity:
            key = x.numpy().tobytes()
            if key in self.recent:
                self.hits+=1
                self.recent.move_to_end(key)
                return self.recent[key].clone()
        self.misses+=1
        y = self.fn(x.to(self.device)).cpu()
        if self.capacity:
            if len(self.recent)==self.capacity:
                old,tensor=self.recent.popitem(last=False)
                self.payload-=len(old)+tensor.nbytes
            self.recent[key]=y.clone()
            self.payload+=len(key)+y.nbytes
        return y
