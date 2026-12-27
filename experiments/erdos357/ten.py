from two_byte import words,D

def export():
    W=sorted(words());print(len(W)+2)
    for w in W:print(int.from_bytes(w,'little'))
    for a in D[4:6]:print(sum(1<<x for x in a))

if __name__=='__main__':export()
