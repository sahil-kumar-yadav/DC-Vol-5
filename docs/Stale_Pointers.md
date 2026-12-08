# Stale volume pointers in earlier volumes (to fix by hand; this repo does not edit them)
Volume map now: Vol 4 quantisation/sampling consequences; Vol 5 information theory AND error-control coding; Vol 8 cellular. Vols 6, 7, 9, 10 are not fixed.
## A. References to Volume 6 / 7 / 9 / 10 (should become Volume 5 for error-control coding, or `a later volume`)
- dc-vol-1/chapters/ch02.tex:220: \citep{itu2160}. Volume~10 explains each of them.
- dc-vol-1/chapters/ch08.tex:25: Volume~6.
- dc-vol-1/chapters/ch08.tex:435: Any introductory text on digital logic design covers gates and adders in more depth, including faster adders such as the carry-lookahead adder. Parity
- dc-vol-1/chapters/ch13.tex:195: The two cases are different kinds of loss (a reduction of SNR against a small probability of a wrong bit), so the numbers cannot be compared one-to-on
- dc-vol-1/chapters/ch13.tex:289: Quantisation noise is analysed in Volume~4, and error-control coding in Volume~6. The next chapter studies the waveforms themselves: what a signal is 
- dc-vol-1/chapters/ch16.tex:111: \item The \emph{channel encoder} adds a few carefully designed extra bits so that errors caused by the channel can be detected or corrected (\emph{err
- dc-vol-1/chapters/ch16.tex:193: For small $p$, repetition helps a great deal because errors become much rarer ($p^2$ instead of $p$), but each improvement costs more bits. Using five
- dc-vol-1/chapters/ch20.tex:167: The receiver counted ones in the first group of nine: now an odd number, so the parity check \emph{failed}. Notice what this does and does not tell us
- dc-vol-1/chapters/ch20.tex:298: The performance of polar and other signalling schemes in noise is analysed in the volumes on digital modulation, and retransmission and error-correcti
- dc-vol-1/chapters/ch21.tex:157: The modulator's bit rate is not what the user sees. Between them sit error-protection (the channel code, Volume~6) and protocol overhead (headers, Cha
- dc-vol-1/chapters/ch22.tex:148: For $p=10^{-6}$, $Lp = 0.012$, and the approximation $P_{\text{loss}}\approx Lp$ gives $0.012$, against the exact $0.011928$. \emph{Agreed.} For $p=10
- dc-vol-1/chapters/ch24.tex:59: \item \emph{Channel encoder}: adds structured redundancy so the receiver can find and fix errors (Chapter~\ref{ch:comm-system}; Volume~6).
- dc-vol-1/chapters/ch24.tex:118: Two lessons follow. First, ``almost error-free'' is not enough for data: one wrong bit can corrupt a file, so systems aim for error rates of $10^{-9}$
- dc-vol-1/chapters/ch24.tex:156: \paragraph{Where the book goes next.} Volume~2 develops the mathematics used so far, Volume~3 the mathematics of signals and Fourier analysis, Volume~
- dc-vol-2/chapters/ch02.tex:243: \paragraph{The problem it solves.} A receiver wants a very cheap way to notice that a bit has been flipped by noise. A tiny piece of arithmetic that o
- dc-vol-2/chapters/ch02.tex:307: \paragraph{One more property.} Because $x\oplus x=0$, XOR-ing a message $m$ with a key $k$ and then again with $k$ restores $m$: $m\oplus k\oplus k=m\
- dc-vol-2/chapters/ch02.tex:310: A parity bit does not tell \emph{which} bit is wrong, and it cannot catch two errors. It detects; it does not correct. Detecting and correcting severa
- dc-vol-2/chapters/ch02.tex:358: \item Arithmetic modulo $2$ is XOR. An even-parity bit is the XOR of the data bits; it detects every odd number of flips and misses every even number.
- dc-vol-2/chapters/ch02.tex:410: Fractions, ratios and percentages are treated at length in school texts and in the early chapters of \citet{stroud2013}. The parity bit and its genera
- dc-vol-2/chapters/ch07.tex:106: Write each bit as $+1$ (for \texttt{0}) or $-1$ (for \texttt{1}), so a pattern of $N$ bits is a vector with entries $\pm1$. Then $\mathbf{x}\cdot\math
- dc-vol-2/chapters/ch14.tex:23: A single radio link has one transmitted number and one received number. Modern systems use several antennas at each end, so that several numbers are s
- dc-vol-2/chapters/ch16.tex:23: A receiver never knows exactly which bit was sent. Noise flips some bits at random, a fading channel is strong one moment and weak the next, and the d
- dc-vol-2/chapters/ch16.tex:164: \paragraph{Packets.} If bits are corrupted independently, each correctly with probability $1-p$, then by \cref{eq:pr-indep} all $n$ bits are correct w
- dc-vol-2/chapters/ch16.tex:171: For $p=0.1$ this is $3(0.01)(0.9)+0.001=0.028$. The lab simulates $200\,000$ trials and finds $0.0279$. \emph{Agreed.} The error probability fell from

## B. `Volume 5` used for lossy image/audio/video compression (Vol 5 covers lossless source coding only: Huffman, arithmetic, run-length)
- dc-vol-1/chapters/ch11.tex:149: This is why compression (Volume~5) matters so much: a raw photograph is large.
- dc-vol-1/chapters/ch11.tex:275: Image compression, which reduces the raw sizes of \cref{tab:image-sizes} by large factors, is the subject of Volume~5. The next chapter applies the sa
- dc-vol-1/chapters/ch12.tex:257: The sampling theorem and quantisation noise are developed in Volume~4, and the compression of audio and video in Volume~5. The next chapter looks at t
- dc-vol-1/chapters/ch16.tex:110: \item The \emph{source encoder} turns the message into bits, and removes unnecessary bits (\emph{compression}, Volume~5). Chapters~\ref{ch:text-ascii-
