# 輸入：own_f miss_f own_r miss_r → 共同／股內變異（扣掉抽樣）
{f=$1+$2;r=$3+$4;if(f<4||r<4)next;n++;a=$2/f;b=$4/r;sa+=a;sb+=b;ab+=a*b;wa+=$2*($2-1)/(f*(f-1));wb+=$4*($4-1)/(r*(r-1));o=$2+$4;if(o>=3){k++;if($2==0||$4==0)one++;p=1;q=1;for(i=0;i<o;i++){p*=(f-i)/(f+r-i);q*=(r-i)/(f+r-i)}ex+=(f>=o?p:0)+(r>=o?q:0)}}
END{ma=sa/n;mb=sb/n;c=ab/n-ma*mb;w=(wa/n-ma*ma+wb/n-mb*mb)/2;printf "%s sites %d miss fwd %.4f rev %.4f shared var %.6f within var %.6f shared frac %.2f | >=3 misses: %d, one-strand %d, chance %.1f\n",tag,n,ma,mb,c,w,c/w,k,one,ex}
