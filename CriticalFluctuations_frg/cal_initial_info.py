import numpy as np
# import math
def cal_TmuB(sNN):
    a = 1307.5
    Tcf0 = 158.4
    muB = a / (1 + 0.288 * sNN)
    T = Tcf0 / (1 + np.exp(2.6 - np.log(sNN) / 0.45))
    return T/1000, muB / 1000

sNN_value = float(input("请输入 sNN 的值: "))
print(cal_TmuB(sNN_value))

