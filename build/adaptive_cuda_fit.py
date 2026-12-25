"""Optional CUDA graph replay of the existing 2400-step residual fit."""
import math


def fit_cuda(x,y,shares,params,batches):
    import torch
    from gsrim.residual_stopping import DIMS
    if not torch.cuda.is_available():
        raise RuntimeError('CUDA PyTorch required for --cuda-graph')
    steps=len(batches)
    torch.backends.cuda.matmul.allow_tf32=False
    stream=torch.cuda.Stream()
    with torch.cuda.stream(stream):
        x,y,shares=x.cuda(),y.cuda(),shares.cuda()
        weights=[p.detach().cuda().requires_grad_(True) for p in params]
        indices=torch.as_tensor(batches,dtype=torch.int64,device='cuda')
        rates=torch.tensor([.00015 + (.004-.00015)*(.5+.5*math.cos(math.pi*i/steps))
                            for i in range(steps)],device='cuda')
        idx=torch.zeros(1,dtype=torch.int64,device='cuda')
        rate=rates[0].clone()
        opt=torch.optim.AdamW(weights,lr=rate,weight_decay=.02,capturable=True,fused=True)
        def iteration():
            batch=indices.index_select(0,idx)[0]
            rate.copy_(rates.index_select(0,idx)[0])
            opt.zero_grad(set_to_none=True)
            yy=x[batch].reshape(3,-1,DIMS[0])
            for i in range(0,len(weights),2):
                yy=torch.bmm(yy,weights[i])+weights[i+1]
                if i<len(weights)-2:
                    yy=torch.tanh(yy)
            estimate=(yy.reshape(3,-1,4).exp()*shares[batch]).sum(-1).log()
            loss=torch.nn.functional.smooth_l1_loss(estimate,y[batch],beta=.075)
            loss.backward()
            opt.step()
            idx.add_(1)
        warmup=5
        for _ in range(warmup):
            iteration()
        graph=torch.cuda.CUDAGraph()
        with torch.cuda.graph(graph,stream=stream):
            iteration()
        for _ in range(warmup,steps):
            graph.replay()
        if idx.item()!=steps or any(int(opt.state[p]['step'].item())!=steps for p in weights):
            raise ArithmeticError('Incomplete CUDA fit')
        if not all(bool(torch.isfinite(p).all()) for p in weights):
            raise ArithmeticError('Nonfinite fit')
        return [(w.detach().cpu().numpy(),b.detach().cpu().numpy())
                for w,b in zip(weights[::2],weights[1::2])]
