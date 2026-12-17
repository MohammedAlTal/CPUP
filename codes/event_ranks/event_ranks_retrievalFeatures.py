import numpy as np


def retrieval_features(singles, pairs, control, memory):
    """Encode two tail directions with exchangeable parents and grouped, nested feature blocks."""
    a, b = singles[pairs[:,0]], singles[pairs[:,1]]
    left, right = np.linalg.norm(a,axis=1,keepdims=True), np.linalg.norm(b,axis=1,keepdims=True)
    cosine = (a*b).sum(1,keepdims=True)/np.maximum(left*right,1e-12)
    blocks = []
    for direction in (1,-1):
        u, v = a*direction, b*direction
        z = np.stack(np.broadcast_arrays(
            u+v, abs(u+v), control, singles.std(axis=0), direction,
            np.minimum(u,v), np.maximum(u,v), abs(u-v), u*v,
            np.minimum(left,right), np.maximum(left,right), cosine,
            direction*memory[:,:,0], memory[:,:,1], memory[:,:,2],
            direction*memory[:,:,3], memory[:,:,4], memory[:,:,5], memory[:,:,6],
            direction*memory[:,:,7], memory[:,:,8], memory[:,:,9], memory[:,:,10],
            direction*(memory[:,:,7]-memory[:,:,3]), memory[:,:,8]-memory[:,:,4],
        ),axis=-1)
        blocks.append(z.reshape(-1,z.shape[-1]).astype(np.float32))
    return np.vstack(blocks)
