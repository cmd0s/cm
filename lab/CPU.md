# ECPP · weryfikacja, dyskryminanty i liczba procesów

Zmiany w [silniku CM](../lib/ecpp.c) i [weryfikatorze](../lib/pari.c) wprowadzono w commicie `8168ca2`. Badamy ten sam wariant MPI na jednym MacBooku Pro M4 Max (12 rdzeni wydajnościowych, 4 energooszczędne, 64 GiB RAM). Wszystkie próby wykonano lokalnie, bez GPU. Każda konfiguracja MPI ma jednego koordynatora. Pozostałe procesy wykonują przydzielone zadania. System operacyjny decyduje, na których rdzeniach pracują.

## 1. Wielowątkowa kontrola tego samego pliku

Zastosowano tę samą, ukończoną parę plików `proof.cert1` i `proof.cert2` dla 10^2000 + 4561. Skrypt `lab/verify.py` odtwarza z nich pełny certyfikat, kontroluje SHA-256 i mierzy dwa osobne sprawdzenia. Czas CM jest czasem rzeczywistym samego sprawdzenia `-c`. Dla GP pomiar obejmuje również odczyt, konwersję i start oddzielnego procesu. Są to dwa sprawdzenia korzystające z PARI. Po jednej próbie przy każdym ustawieniu.

| Weryfikacja | 1 wątek | 7 wątków | Przyspieszenie |
|---|---:|---:|---:|
| CM | 22,66 s | 3,25 s | 6,96× |
| PARI/GP | 22,63 s | 3,30 s | 6,86× |

[CSV z czasami i skrótami plików](verification-threads.csv). Wyniki odnoszą się wyłącznie do czasu kontroli. Testy regresyjne obejmują złożoną końcową wartość q i zbyt małą wartość q, która mogła przejść starą kontrolę po dwukrotnym podniesieniu nierówności do kwadratu.

## 2. Kolejność kandydatów

Dla identycznego B = 2^24 porównujemy `fixed24` i `ranked24`. Pierwszy wariant zaczyna od najmniejszej możliwej następnej liczby. Drugi uwzględnia największy czynnik pierwszy liczby klas h, ponieważ duży czynnik często podnosi stopień wielomianu przy znajdowaniu pierwiastków w fazie drugiej. [Reguła punktacji i parametry](README.md) są opisane w instrukcji. Ostateczne kryterium wyboru to całkowity czas zweryfikowanego dowodu.

## 3. Porównanie 8, 12 i 16 procesów

Wejście to 10^1500 + 2329. W każdym teście sprawdzanie CM i dodatkowe sprawdzanie GP użyły po 7 wątków. Podano mediany dwóch prób, w kolejności profili A, B, B, A. Czas CM obejmuje obie fazy, zapis i sprawdzanie `-c`. Czas GP jest dodatkowy.

| Procesy | Profil | CM | GP | Kroki | Kroki z największym czynnikiem h ≥ 11 | Pierwiastki, suma CPU |
|---:|---|---:|---:|---:|---:|---:|
| 8 | fixed24 | 28,55 s | 1,19 s | 118 | 15 | 30,79 s |
| 8 | ranked24 | 26,60 s | 1,14 s | 114 | 6 | 23,67 s |
| 12 | fixed24 | 24,25 s | 1,10 s | 106 | 14 | 27,48 s |
| 12 | ranked24 | 24,65 s | 1,12 s | 110 | 6 | 24,01 s |
| 16 | fixed24 | 27,90 s | 1,11 s | 105 | 13 | 30,21 s |
| 16 | ranked24 | 27,73 s | 1,11 s | 109 | 10 | 27,57 s |

[Wszystkie 12 pomiarów](scaling-mpi.csv). Dla danego profilu i liczby procesów kolejne powtórzenia zachowały identyczne matematyczne wiersze pierwszej fazy. Zmiana liczby pracowników zmienia rozmiar partii i sam łańcuch. Najniższe mediany obu profili uzyskano przy 12 procesach. To uzasadnia wybór 12 procesów do dalszych testów. Wyniki nie przesądzają, które ustawienie najlepiej sprawdzi się na każdym wejściu.

## Liczby testowe

Dla 3000 i 5000 cyfr wybrano odpowiednio 10^3000 − 4029 oraz 10^5000 − 3027 z [tabeli A033874](https://oeis.org/A033874/b033874.txt). Dla 10 000 cyfr użyto 10^9999 + 33603 z [A096548](https://oeis.org/A096548). Lokalny test `ispseudoprime` potwierdził przydatność każdego wejścia do prób. Za zakończenie testu uznajemy dopiero pełny dowód sprawdzony przez CM oraz PARI/GP z kontrolą powiązania plików obu faz i eksportu Primo.

## Koszt wyboru dyskryminantu na 2001 cyfrach

Dla 10^2000 + 4561 powtórzono każdy wariant dwa razy przy ośmiu procesach i siedmiu wątkach weryfikacji. Pierwszą serię wykonano w kolejności ranked24, fixed24, fixed24, ranked24. Dopiero po obejrzeniu wyników dobrano łagodniejszą karę i wykonano dwie próby ranked12. Wejście służyło do strojenia parametrów.

| Profil | Kroki | Testy pierwszości | Kroki z czynnikiem h ≥ 11 | CPU pierwiastków w tych krokach | CPU wszystkich pierwiastków | Faza 1 | CM z GP |
|---|---:|---:|---:|---:|---:|---:|---:|
| fixed24 | 154 | 12 446 | 38 | 109,92 s | 150,74 s | 49,38 s | 84,96 s |
| ranked24 | 170 | 16 453 | 21 | 44,30 s | 103,32 s | 65,69 s | 95,14 s |
| ranked12 | 160 | 13 441 | 23 | 77,30 s | 117,23 s | 52,56 s | 82,55 s |

[Wyniki sześciu przebiegów](discriminants.csv). Czas CPU to suma po pracownikach, a kolumny fazy 1 oraz CM z GP mierzą czas rzeczywisty. Mocniejsza kara zmniejsza koszt znajdowania pierwiastków, ale dostarcza dłuższy łańcuch i wymaga większej liczby testów w pierwszej fazie. Łagodniejsza kara obniżyła łączny czas o 2,8% względem fixed24 na tym wejściu. Oryginalny profil pozostaje dostępny.

## 4 i 6. Protokół prób od 3000 do 10 000 cyfr

Wybrano 12 lokalnych procesów MPI z osobnym limitem 11 wątków weryfikacji. Na 3000 cyfrach kolejność to fixed24 i ranked12, na 5000 odwrotna. Na każdym z tych dwóch wejść oba warianty wykonują po jednym pełnym przebiegu. Do próby 10 000 cyfr skrypt wybiera zwycięzcę porównania na 5000 cyfrach według czasu CM razem z kontrolą GP. Przy dokładnym remisie pierwszeństwo ma fixed24. Nie stosuje się współdzielonego katalogu CM_ECPP_TMPDIR. Każdy przebieg startuje z pustego katalogu.

```sh
caffeinate -s python3 -B lab/large.py s2-long --ranks 12 --ranked ranked12
python3 -B lab/progress.py s2-long
```

Oryginalne dane robocze znajdują się wyłącznie na Macu. Przy powtarzaniu prób w tym samym katalogu należy użyć nowej etykiety serii. Więcej szczegółów zawiera [instrukcja obsługi](README.md).

## Porównanie na 3000 i 5000 cyfrach

| Cyfry | Profil | Kroki | Z czynnikiem h ≥ 11 | CPU pierwiastków | Faza 1 | CM z kontrolą | Dodatkowe GP | Razem |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3000 | fixed24 | 235 | 68 | 686,51 s | 202,04 s | 292,34 s | 9,17 s | 301,51 s |
| 3000 | ranked12 | 217 | 47 | 530,68 s | 187,45 s | 264,05 s | 8,62 s | **272,68 s** |
| 5000 | ranked12 | 396 | 102 | 3594,24 s | 1711,39 s | 2249,29 s | 58,80 s | 2308,09 s |
| 5000 | fixed24 | 401 | 142 | 4435,84 s | 1614,51 s | 2209,33 s | 56,51 s | **2265,84 s** |

Ostatnia kolumna to suma czasu CM i GP przed zaokrągleniem. Faza 1 jest częścią czasu CM. Czasy CPU poszczególnych pracowników nakładają się. Każdy z czterech dowodów przeszedł obie kontrole i audyt plików. To po jednej próbie na profil i liczbę. Oba profile zawierają nasze wcześniejsze optymalizacje. Porównanie z oryginalnym CM 0.4.4 dotyczy [wcześniejszej serii](LARGE-MPI.md).

Przy 3000 cyfrach `ranked12` obniżył koszt CPU pierwiastków o 22,7% i skrócił czas całkowity o 9,6%. Przy 5000 cyfrach zaoszczędził 19,0% CPU pierwiastków, a całkowity czas wzrósł o 1,9%. Dlatego do próby 10 000 cyfr wybrano `fixed24`. Heurystyka pozostaje opcjonalna.

### Znaczenie rozmiaru bieżącej liczby

Licznik testów prawdopodobnej pierwszości (PRP) na 5000 cyfrach spadł z 81 793 do 77 713. Rozkład pracy według długości p na wejściu do każdego kroku wyjaśnia, dlaczego mniejsza liczba testów mogła kosztować więcej czasu.

| Cyfry p | Profil | Kroki | Testy PRP | Czas testów PRP | Czas fazy 1 w przedziale |
|---|---|---:|---:|---:|---:|
| 4001–5000 | fixed24 | 82 | 26 290 | 636,32 s | 964,56 s |
| 4001–5000 | ranked12 | 92 | 32 493 | 807,19 s | 1137,39 s |
| 1–4000 | fixed24 | 319 | 55 503 | 423,61 s | 649,94 s |
| 1–4000 | ranked12 | 304 | 45 220 | 353,45 s | 574,00 s |

W najdroższym przedziale przybyło 6203 testów i 170,87 s pracy nad PRP. Na mniejszych liczbach ubyło 10 283 testów, co dało oszczędność 70,16 s. Łącznie testy trwały o 100,72 s dłużej. Przy kolejnym eksperymencie warto wyceniać utratę bitów redukcji według zmierzonego kosztu testów na danej długości p. Ocena takiej reguły wymaga kolejnych wejść.
