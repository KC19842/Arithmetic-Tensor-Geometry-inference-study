"""Measurements of error and prediction quality. No approximate hits allowed."""
import torch
LIMITS = dict(relative_l2=1e-4, kl_nats=1e-6, changed=0)
def evaluate(outputs,reference,labels,limits=LIMITS):
    p,q = reference.double(),outputs.double()
    if p.shape!=q.shape or not torch.isfinite(q).all() or not torch.isfinite(p).all():
        raise ValueError("Non-finite or incompatible logits.")
    delta = q-p
    scale = p.norm().item() or 1
    logp,logq = p.log_softmax(-1),q.log_softmax(-1)
    kl = ((logp-logq)*logp.exp()).sum(-1).mean().item()
    predicted = q.argmax(-1)
    measures = dict(relative_l2=delta.norm().item()/scale,
        kl_nats=max(0.,kl),max_abs=delta.abs().max().item(),
        changed=int((predicted!=p.argmax(-1)).sum()), count=labels.numel(),
        correct=int((predicted==labels).sum()))
    measures['passed'] = all(measures[k]<=limits[k] for k in limits)
    return measures
