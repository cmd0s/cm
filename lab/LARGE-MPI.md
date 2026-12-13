# ECPP na 8 procesach · 13 grudnia 2026

Na tym MacBooku skróciliśmy czas pełnego przebiegu CM **6,09 razy dla 1501 cyfr** i **3,40 razy dla 2001 cyfr** w porównaniu z oryginalnym CM 0.4.4 w trybie MPI. Po doliczeniu dodatkowego sprawdzenia zapisanego dowodu przez PARI/GP współczynniki wynoszą odpowiednio **5,14× i 2,93×**. Każdy wariant wykonano dwukrotnie. Wyniki dotyczą dwóch konkretnych liczb i tej konfiguracji.

[Osiem pomiarów i sumy SHA-256](large-mpi8-v1.csv) · [Przygotowanie Maca](README.md) · [Pierwsza seria](RESULTS.md)

## Pomiary

Czasy rzeczywiste w sekundach obejmują start MPI, obie fazy, zapis i kontrolę CM przez `-c`. Pierwsza para zaczynała się od `fixed24`, druga od oryginału. Dla każdej liczby i wersji mediana jest średnią dwóch czasów. Przyspieszenie w podsumowaniu jest ilorazem median.

| Wejście | Para | Oryginał MPI [s] | fixed24 [s] | CM | CM z dodatkową kontrolą GP |
|---|---:|---:|---:|---:|---:|
| 10^1500 + 2329 | 1 | 214,75 | 35,04 | 6,13× | 5,16× |
| 10^1500 + 2329 | 2 | 211,82 | 34,98 | 6,06× | 5,11× |
| 10^2000 + 4561 | 1 | 344,05 | 101,80 | 3,38× | 2,91× |
| 10^2000 + 4561 | 2 | 347,89 | 101,70 | 3,42× | 2,95× |

| Cyfry | Mediany CM [s] | Iloraz | Mediany CM z GP [s] | Iloraz | Najkrótszy CM oryginału / najdłuższy CM fixed24 |
|---:|---:|---:|---:|---:|---:|
| 1501 | 213,29 → 35,01 | 6,09× | 220,02 → 42,83 | 5,14× | 6,04× |
| 2001 | 345,97 → 101,75 | 3,40× | 363,46 → 124,00 | 2,93× | 3,38× |

Ostatnia kolumna opisuje tylko zaobserwowany rozrzut. Dwie próby nie wystarczą do wyznaczenia wiarygodnego przedziału ufności. Dla każdego wejścia obie wersje korzystały z tego samego limitu ośmiu procesów. Nie porównujemy tu wersji szeregowej z MPI.

## Źródło zysku i jego koszt

W obu przypadkach dominuje oszczędność przy usuwaniu małych czynników z rzędów krzywych. Oryginał MPI użył B = 2^29, a `fixed24` użył B = 2^24. W tej konfiguracji każdy z siedmiu pracowników tworzył osobną grupę. Profil korzysta też z poprawki ostatniej partii testów prawdopodobnej pierwszości. Porównanie mierzy łączny efekt zmian. Adaptacja szeregowa, skalowanie punktów oraz kolejka dynamiczna były wyłączone.

| Cyfry | Przygotowanie iloczynu liczb pierwszych [s] | NWD [s] | Cała pierwsza faza [s] | Kroki | Testy prawdopodobnej pierwszości |
|---:|---:|---:|---:|---:|---:|
| 1501 | 15,32 → 0,27 | 171,65 → 6,29 | 197,03 → 18,95 | 94 → 118 | 5194 → 7651 |
| 2001 | 15,07 → 0,28 | 266,34 → 9,64 | 308,23 → 49,57 | 129 → 154 | 8438 → 12446 |

Mniejsze B daje dłuższe łańcuchy i więcej testów. Dla 2001 cyfr czas CPU wydany na znajdowanie pierwiastków w drugiej fazie wzrósł z 93,30 do 150,45 s w sumie po pracownikach. W `fixed24` 38 ze 154 kroków miało największy czynnik pierwszy liczby klas co najmniej 11. Pochłonęły one ok. 110 s CPU, czyli 73% kosztu znajdowania pierwiastków. Do tej analizy przypisano różnice skumulowanego licznika w `proof.cert2` do numerów kroków z logu. Czasy CPU pracowników pokrywają się w czasie rzeczywistym.

Kolejny eksperyment powinien sprawdzić, czy warto preferować kandydatów o tańszej przewidywanej drugiej fazie, zachowując możliwość użycia pozostałych. O wyniku zdecyduje łączny czas wraz z weryfikacją. Potrzebne są nowe liczby, w szczególności wejścia o 3000 i 5000 cyfrach.

## Kontrola poprawności i warunki

- Użyto tych samych plików wykonywalnych MPI co w [pierwszej serii](RESULTS.md). Kod C pochodzi z tagu `0.4.4` i z commitu `822a84a` odpowiednio dla oryginału i wariantu badanego. Obie kompilacje ograniczały PARI do jednego wątku na proces.
- MacBook z Apple M4 Max i 64 GiB RAM, macOS 27.2.1, Apple Clang 17, Open MPI 5.0.11. Jeden koordynator i siedmiu pracowników na localhost. Każda próba miała własny pusty katalog i nie korzystała z `CM_ECPP_TMPDIR`. W danej chwili działała jedna próba.
- Osiem certyfikatów przeszło kontrolę CM i oddzielne sprawdzenie pliku przez `primecertisvalid` w PARI/GP. Oba mechanizmy używają PARI. Sprawdzono cel dowodu, dane obu faz oraz zgodność pól eksportu Primo. Nie uruchamiano programu Primo.
- Dla każdej pary powtórzeń tego samego profilu i wejścia otrzymano identyczny łańcuch pierwszej fazy. W drugiej fazie niektóre współczynniki krzywych i punkty różniły się między powtórzeniami, dlatego pliki końcowe mają różne sumy SHA-256. Wszystkie odpowiadają właściwym liczbom.

## Odtworzenie

Poniższe polecenia obliczają statystyki z dołączonego CSV. Nie wymagają uruchamiania MPI.

```sh
python3 -B lab/paired.py lab/large-mpi8-v1.csv --ranks 8 --cases p1501 p2001 --profile fixed24 --repeat 2
python3 -B lab/paired.py lab/large-mpi8-v1.csv --ranks 8 --cases p1501 p2001 --profile fixed24 --repeat 2 --include-gp
```

Aby ponowić obliczenia, użyj [instrukcji budowy i porównania dużych liczb](README.md). Oryginalna etykieta lokalnych danych to `large-mpi8-v1`. Zestawienie źródłowe można odtworzyć z nich poleceniem `python3 -B lab/report.py large-mpi8-v1`. Katalogi robocze, pełne certyfikaty i logi pozostają na Macu.
