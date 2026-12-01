#pragma once
template<class U>
void scatter(U ctl,U &a,U &b,U &c,U &d){
    U sa=ctl&a&~b,sb=ctl&b&~a;
    U add=sa&~d, turn_b=sa&d, turn_a=sb&~c, remove=sb&c;
    U cross=(turn_b&~c)|(turn_a&d);
    a^=turn_a|turn_b; b^=turn_a|turn_b;
    c^=cross|remove; d^=cross|add;
}
