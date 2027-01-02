import truth
def design():
    for m in (200,400):
        yield 1200,(.02,.8,m,1.,0.,18)

def sample(params,seed):
    # Pair with the original full-mask runs, with more bits and a higher click ceiling.
    seed[1]=sum((i+1)*ord(c) for i,c in enumerate('truth'))
    seed[2]+=2
    return truth.sample(params,seed,repair=True)
