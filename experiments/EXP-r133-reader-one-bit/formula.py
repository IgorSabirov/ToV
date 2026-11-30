"""Ordered term rules. The predictor has no access to a fine graph or a case key."""
from dataclasses import dataclass


def L(x):
    return ("l",x)


def R(x):
    return ("r",x)


def J(x,y):
    return ("v",x,y)


p,q,n,a,b,c,t,x,y,z = "p q n a b c t x y z".split()
any_term = "_"
# Each line is (rule, left neighbor/center/right neighbor, reader, owner).
# Repeated variables must bind the same literal term. 'anchor' is never bound
# by matching; it exists only in the explicitly augmented experiment.
empty = [("empty",(p,J(R(x),t),n),J(x,t),J(x,t))]
low = [
    ("two_neighbors_equal",(J(a,b),q,J(a,b)),J(J(R(a),L(b)),R(b)),J(L(q),L(R(q)))),
    ("deep_join",(p,J(J(J(b,x),y),z),n),J(J(J(R(b),x),y),z),J(J(J(R(b),x),y),z)),
    ("right_piece",(J(R(L(b)),R(b)),q,n),R(b),q),
    ("join_at_left",(J(b,t),q,n),J(R(b),t),q),
    ("ordinary_left",(p,q,n),R(p),q)]
reader = J(R(R(R(a))),L(L(L(b))))
hidden = J(R(R(R("anchor"))),L(L(L(b))))
high = [
    ("two_neighbors_equal",(p,J(a,b),p),reader,J(R(p),L(a))),
    ("middle_of_c",(J(b,any_term),J(R(L(c)),L(R(c))),J(any_term,a)),reader,J(R(c),L(a))),
    ("across_c_a",(J(R(b),L(c)),J(R(c),L(a)),n),reader,J(R(L(c)),L(R(c)))),
    ("right_of_b",(J(L(b),L(R(b))),J(R(R(b)),t),n),hidden,J(R(R(R(b))),t)),
    ("inside_left_c",(J(b,L(L(c))),J(L(R(L(c))),L(R(R(L(c))))),n),hidden,q),
    ("right_of_c",(J(b,L(c)),J(L(R(c)),L(R(R(c)))),J(any_term,L(L(a)))),reader,J(R(c),L(a)))]


def match(pattern, value, env):
    if isinstance(pattern,str):
        if pattern == any_term:
            return True
        return env.setdefault(pattern,value) == value
    return (value[0]==pattern[0] and len(value)==len(pattern) and
            all(match(k,v,env) for k,v in zip(pattern[1:],value[1:])))


def build(expr, env):
    if isinstance(expr,str):
        return env[expr]
    op = expr[0]
    u = build(expr[1],env)
    if op == "l":
        return u[1] if u[0]=="v" else L(u)
    if op == "r":
        return u[2] if u[0]=="v" else R(u)
    v = build(expr[2],env)
    return u[1] if u[0]=="l" and v==R(u[1]) else J(u,v)


@dataclass(frozen=True)
class Answer:
    rule: str
    reader: tuple | None
    owner: tuple | None


def predict(neighbors, center_label, was_empty, *, anchor=None):
    rules = empty if was_empty else (high if center_label & 8 else low)
    for name,pattern,reader_expr,owner_expr in rules:
        env = {"q":neighbors[1]}
        if anchor is not None:
            env["anchor"] = anchor
        if all(match(k,v,env) for k,v in zip(pattern,neighbors,strict=True)):
            owner = build(owner_expr,env)
            if reader_expr==hidden and anchor is None:
                return Answer(name,None,owner)
            return Answer(name,build(reader_expr,env),owner)
    return Answer("outside_patterns",None,None)
