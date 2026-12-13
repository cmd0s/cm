# Pierwsza seria pomiarów CM 0.4.4 na MacBooku, 13 grudnia 2026

W porównaniu jednowątkowym ten sam profil `fast24` był szybszy dla **7 z 8** liczb. Suma median dla ośmiu liczb spadła z 917,12 do 496,61 s, czyli o 45,9%. W tej sumie każda liczba występuje raz, więc o wyniku w dużej mierze decydują najdłuższe zadania. To opis tej próbki. Część liczb była użyta do strojenia.

## Pełny przebieg, jeden proces

Każda para dotyczy tej samej liczby. Czasy w sekundach obejmują uruchomienie, obie fazy, zapis i sprawdzenie CM przez `-c`. Podano mediany, a przy pojedynczej próbie jej czas. Współczynnik to czas wersji odniesienia podzielony przez czas `fast24`. Wartość poniżej 1 oznacza spowolnienie.

| Przypadek | Cyfry | Prób na wariant | Oryginał [s] | fast24 [s] | Współczynnik | Kroki przed → po |
|---|---:|---:|---:|---:|---:|---:|
| m2203 | 664 | 3 | 12,40 | 5,68 | 2,18× | 52 → 57 |
| m3217 | 969 | 2 | 27,15 | 30,01 | 0,90× | 74 → 89 |
| p1001 | 1001 | 3 | 34,13 | 25,96 | 1,31× | 79 → 94 |
| q1001 | 1001 | 2 | 41,82 | 34,79 | 1,20× | 85 → 99 |
| m4253 | 1281 | 1 | 191,63 | 78,52 | 2,44× | 88 → 114 |
| p1301 | 1301 | 1 | 194,69 | 72,56 | 2,68× | 94 → 111 |
| m4423 | 1332 | 2 | 174,32 | 96,11 | 1,81× | 91 → 120 |
| p1501 | 1501 | 1 | 240,97 | 152,96 | 1,58× | 106 → 135 |

`mK` oznacza 2^K − 1. Pozostałe liczby to `p1001 = 10^1000 + 453`, `q1001 = 10^1000 + 10^700 + 2247`, `p1301 = 10^1300 + 11523`, `p1501 = 10^1500 + 2329`.

## Co dało największy zysk

- **Granica B.** Dla m4253 długość wejścia to 4253 bity. Oryginał stosuje B = 2^28 przez cały łańcuch. Po włączeniu samej adaptacji zmierzono 98,59 s. Adaptacja z limitem 2^24 dała 77,48 s, a dołączenie skalowania punktów 78,52 s. W porównaniu oryginału z `fast24` czas części liczącej NWD spadł ze 124,37 do 6,46 s. Dłuższy łańcuch zwiększył koszt drugiej fazy z 26,99 do 33,50 s.
- **Ryzyko zbyt małego B.** Dla m3217 czas NWD spadł z 9,78 do 3,34 s, ale czas drugiej fazy wzrósł z 7,93 do 13,52 s, a cały przebieg wydłużył się o 10,6%. Dodatkowy wariant `fast25` dobrany po zaobserwowaniu tego wyniku dał medianę 21,59 s w dwóch próbach. Dla m2203, p1001 i q1001 wariant `fast25` zajął odpowiednio 6,42, 32,64 i 35,72 s w pojedynczych próbach. Na tych trzech liczbach lepszy był `fast24`. W tabeli zachowano ten sam profil dla wszystkich ośmiu liczb.
- **Skalowanie punktów.** Po trzykrotnym odtworzeniu drugiej fazy na identycznym pliku pierwszej fazy p1001 mediana czasu procesu z kontrolą CM spadła z 12,95 do 12,61 s (2,6%). Mediana czasu CPU w samej konstrukcji punktów spadła z 2,92 do 2,64 s. Ten eksperyment oddziela wpływ konstrukcji punktu od zmiany łańcucha.
- **Następny kierunek.** Warto porównać koszt pierwszej i drugiej fazy w przeliczeniu na bit skrócenia liczby, włącznie z czasem znajdowania pierwiastków wielomianów. Dla p1501 po zmianach sama ta część zajęła 46,70 s CPU. Przed zmianą ustawień domyślnych trzeba ocenić regułę wyboru parametrów na nowych liczbach i powtórzyć najdłuższe próby.

## Open MPI na tym samym Macu

Osiem procesów oznacza jednego koordynatora i siedmiu pracowników. Profile `fixed24` i `dynamic24` wykonano dwukrotnie, odwracając kolejność w drugim pomiarze. Poniżej są mediany pełnego czasu CM w sekundach. Oryginał MPI zmierzono tylko raz dla m2203.

| Przypadek | Oryginał MPI | fixed24 | dynamic24 | Testy pierwszości przy stałej / dynamicznej kolejce |
|---|---:|---:|---:|---:|
| m2203 | 52,12 | 4,96 | 4,95 | 1573 / 2105–2107 |
| p1001 | brak pomiaru | 11,63 | 11,67 | 2914 / 3828–3834 |

W m2203 oryginalny wariant MPI stosował B = 2^29. W pierwszej próbie `fixed24` przygotowanie iloczynu liczb pierwszych skróciło się z 15,89 do 0,28 s, a obliczenia NWD z 32,75 do 1,29 s. Zmieniła się też długość łańcucha z 38 na 46 kroków. Różnica około 10,5× dotyczy tego porównania z kosztownymi ustawieniami oryginału MPI. Dla tej samej liczby zoptymalizowany program szeregowy potrzebował już tylko 5,68 s. Dla p1001 czasy wyniosły 25,96 s w `fast24` i 11,63 s w `fixed24`. Oprócz liczby procesów zmieniają się reguły wyszukiwania i łańcuch, więc to porównanie dostępnych wariantów programu. Nie mierzy samej skalowalności.

Przy jednakowym B i liczbie procesów obie kolejki zwróciły identyczne matematyczne wiersze pierwszej fazy we wszystkich pięciu porównaniach, również na 3 i 4 procesach. Kolumna `chain_sha256` pomija czasy i liczniki. Kolejka dynamiczna wykonywała więcej testów bez wyraźnego zysku czasowego. Na razie zalecam kolejkę stałą.

## Metoda

Apple M4 Max, 64 GiB RAM, macOS 27.2.1 arm64, Apple Clang 17 z `-O3 -mcpu=native`. W obu wersjach użyto GMP 6.3.0, MPFR 4.2.2, MPC 1.4.1, MPFRCX 0.6.3, PARI 2.19.0, FLINT 3.6.0 i Open MPI 5.0.11. Oba warianty mają ten sam limit jednego wątku PARI na proces. W części pomiarów działały równolegle niezależne zadania w łącznym limicie ośmiu procesów obliczeniowych. Planowanie rdzeniami zarządzał macOS. W powtórzeniach porównań odwracano kolejność profili. Zmiany obciążenia i temperatury mogą wpływać na małe różnice. Najdłuższe liczby w serii mają 1501 cyfr.

Skrypt sprawdza wynik kontroli CM w logu, zgodność liczby z wejściem, długość łańcucha oraz `primecertisvalid` w oddzielnym procesie PARI/GP. Czas dodatkowego sprawdzenia jest w kolumnie `gp_s`, poza `wall_s`. CM także korzysta z PARI. Oddzielny proces nie stanowi niezależnej implementacji matematyki weryfikatora. Raport dodatkowo sprawdza sumy plików, kolejne ogniwa i zgodność pól eksportu Primo z danymi certyfikatu. Nie uruchamiano zewnętrznego programu Primo. Dane `phase1_s` i `phase2_s` pochodzą z ostatniego zapisu stanu. Brak czasu drugiej fazy MPI w CSV wynika ze sposobu zapisu licznika w CM. Pełny czas procesu jest mierzony również dla MPI.

## Odtworzenie raportu

Wszystkie 65 ukończonych prób przeszło kontrole. Obejmują 43 pełne próby szeregowe, 6 odtworzeń drugiej fazy i 16 prób MPI. Do porównania szeregowego w pierwszej tabeli wchodzą tylko pełne przebiegi `reference` i `fast24` dla liczb mających oba wyniki. Próba techniczna `mpi-test` zakończyła się blokadą gniazda w piaskownicy przed obliczeniami i została powtórzona jako `mpi-local` z dostępem do lokalnych gniazd.

```sh
python3 -B lab/report.py baseline trial-one trial-m trial-p paired-small paired-1001 \
    confirm-1332 confirm-1501 holdout-969 holdout-1001 \
    alternative-969 alternative-small replay-1001 mpi-local mpi-comparison \
    mpi-eight mpi-eight-compare mpi-eight-reverse \
    > .cm-lab/logs/odtworzone.csv
cmp lab/results.csv .cm-lab/logs/odtworzone.csv
```
