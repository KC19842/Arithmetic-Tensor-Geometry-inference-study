"""Create reproducible batch streams with known labels and explicit overlap."""
import hashlib
import torch
NAMES=('identical','overlap','semantic','random','adversarial')
def streams(data,batch,count,seed):
    x,y=data
    gen = torch.Generator().manual_seed(seed)
    perm = torch.randperm(len(y),generator=gen)
    def get(index):
        return x[index].contiguous(),y[index].contiguous()
    def unique(pool):
        return [get(pool[i*batch:(i+1)*batch]) for i in range(count)]
    if count*batch>len(x): raise ValueError('Too many distinct inputs')
    pool = unique(perm)
    random = unique(torch.randint(len(y),(count*batch,),generator=gen))
    # Clone values, so object identity cannot produce a hit.
    identical=[(pool[0][0].clone(),pool[0][1].clone()) for _ in range(count)]
    overlap=[(pool[i//2][0].clone(),pool[i//2][1].clone()) for i in range(count)]
    # Matching class sequence on every request; unique handwriting per position.
    groups=[perm[y[perm]==k] for k in range(10)]
    sequence = torch.arange(batch)%10
    semantic=[]
    for i in range(count):
        idx=torch.stack([groups[k][i*((batch+9)//10)+j//10] for j,k in enumerate(sequence)])
        semantic.append(get(idx))
    # No reused examples. Also dither every pixel by one intensity level
    # to defeat identical tiles and exact equality, including the background.
    adversarial=[]
    for i in range(count):
        base,labels=pool[i]
        intensity=((base*.3081+.1307)*255).round()
        noise=torch.randint(-1,2,base.shape,generator=gen)
        z=((intensity+noise).clamp(0,255)/255-.1307)/.3081
        adversarial.append((z,labels.clone()))
    return dict(zip(NAMES,(identical,overlap,semantic,random,adversarial)))

def digest(stream):
    h=hashlib.sha256()
    for x,y in stream:
        h.update(x.numpy().tobytes());h.update(y.numpy().tobytes())
    return h.hexdigest()
