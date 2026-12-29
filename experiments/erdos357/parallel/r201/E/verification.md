# §203 E 三流独立验算记录（打开作者正文前）

工作目录 `experiments/erdos357/parallel/r201/E`。Apple clang 21.0.0 (clang-2100.4.1.1)，arm64-apple-darwin27.2.0。下列编译与管道均退出 0；编译无告警。原始标准输出、错误流与资源统计保存在 `streams.log`。独立推导在 `review.md` 第一部分，编译前后源码和势表哈希一致。

```sh
clang++ -std=c++17 -O3 -Wall -Wextra -pedantic streams.cpp -o streams
set -o pipefail
/usr/bin/time -l ./streams ../potential.bin 2>&1 | tee streams.log
shasum -a 256 streams.log streams.cpp review.md ../potential.bin
```

```text
0a9c4b5e57ca18bb4e0c5cb447ad13fafc6cf1a981462f00d515ac66ee5ca492  streams.log
c08badd775f20cf37955cce021f9c6e0239f72e71270b0f811495988510b3e7a  streams.cpp
3dbce6545e5b4d35010e8f5169562e61d32d904e357f7bb6731af96791b26bd5  review.md（仅独立稿，后续另文比较）
3779a220d7eb1852907db70fbddf6bc83866c8732ff5088a3811b19ccd626594  ../potential.bin
```

实测 `E_STREAMS_OK`，2.32 秒，峰值驻留 81,068,032 字节。完整复验 2,097,152 个状态；635,697 个合法，最大势 17；所有合法源的 5,207,629,824 个扩张中，4,156,790,313 个整步冲突排除、1,050,839,511 条合法边全部满足不等式，损失 0 有 988,116 条，1 有 823,512 条。零损反向最短深度 29 处 266 个状态，30 处 0 个；因此 $P_{29}=P_{30}=P$，第 30 次是第一次发现与上轮完全相同，达到全表只需 29 次。

带后缀必要条件的搜索：六步有 540,385 个可起始局部状态，末步 1,266 条候选全冲突；十一步损失串 $0^5 1 0^5$ 有 255,470 个可起始局部状态，第五步 3,495 条候选全冲突；最终均为 0 条。两种斜率在本人的端点选择下，$3m$ 中容量与三流合计相对 $3\alpha n$ 的最大超额为 $116844/6912$（六步，$n=119$）和 $72444/4224$（十一步，$n=239$），均小于三梯抵扣额 33。实际分层计数见日志；资源统计部分随硬件与系统变化。
