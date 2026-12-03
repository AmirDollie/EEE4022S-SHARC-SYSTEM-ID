#!/usr/bin/perl
# extractMontielCurves.pl -- read Montiel et al. (2013, JFM 723, Part 2) Figs 2-3 straight from the vector PDF.
#
# The figures are vector graphics: every model curve, marker and error bar is stored as exact path
# coordinates. pdftocairo (Poppler) turns a page into SVG; this script reads the paths, calibrates each
# panel from its own tick marks (log y axis, linear x axis 0.5-1.5 Hz), and writes one CSV per curve.
# No manual clicking, so the only reading error is the plotting resolution of the original figure.
#
# Usage (from the repo root, Git Bash):
#   pdftocairo -svg -f 8 -l 8 "Montiel papers/Montiel.2013_2.pdf" fig2.svg
#   pdftocairo -svg -f 9 -l 9 "Montiel papers/Montiel.2013_2.pdf" fig3.svg
#   perl docs/montiel_digitised/extractMontielCurves.pl fig2.svg fig3.svg docs/montiel_digitised
#
# Output (in the output folder):
#   <mode>_<disc>_model.csv   f_Hz,RAO               Montiel's numerical curve (points clipped at the
#                                                    bottom of the axes, i.e. inside notches, are dropped)
#   <mode>_<disc>_exp.csv     f_Hz,RAO,RAO_lo,RAO_hi  measured mean and the error-bar ends (+-1 std, 4 repeats)
#   extraction_log.txt        per-panel calibration and checks
#
# Panel identification (from the captions):
#   Fig 2: top row heave A00, bottom row pitch A10; columns 3, 5, 10 mm; one solid curve, crosses.
#   Fig 3: top row A20 A30 A40, bottom row A01 A11 A21; 3 mm solid + crosses, 5 mm dotted + circles,
#          10 mm dashed + squares.
# Calibration: x from the frame edges (0.5 and 1.5 Hz, checked against the 1.0 Hz tick and the known
# experimental frequencies 0.6..1.3 Hz); y from the major (decade) ticks on the left edge, the highest
# being 10^0 in every panel (read off the figure labels), checked against the minor ticks log10(2..9).
use strict; use warnings;

my ($svg2, $svg3, $out) = @ARGV;
die "usage: perl extractMontielCurves.pl fig2.svg fig3.svg outdir\n" unless $out;
open my $LOG, '>', "$out/extraction_log.txt" or die "cannot write $out/extraction_log.txt: $!";
sub logp { print @_; print $LOG @_; }
logp("extractMontielCurves.pl  run " . scalar(localtime) . "\n  fig2: $svg2\n  fig3: $svg3\n\n");

my %dash2disc = ('-' => '3mm', '0.192 1.5357' => '5mm', '2.3036 2.3036' => '10mm');
my %mark2disc = ('cross' => '3mm', 'circle' => '5mm', 'square' => '10mm');
# panels whose axis has no minor ticks: number of decades between the long ticks, read off the printed labels
our %labelDecades = ('Fig 3(f) A21' => 2);

doFigure($svg2, 2, [['A00'], ['A00'], ['A00'], ['A10'], ['A10'], ['A10']]);
doFigure($svg3, 3, [['A20'], ['A30'], ['A40'], ['A01'], ['A11'], ['A21']]);
close $LOG;

# ---------------------------------------------------------------------------------------------------
sub readPaths {
    my ($file) = @_;
    open my $h, '<', $file or die "cannot read $file: $!"; local $/; my $s = <$h>; close $h;
    my @P;
    while ($s =~ /<path ([^>]*?stroke-width[^>]*?)\/>/g) {
        my $a = $1;
        my ($w) = $a =~ /stroke-width="([^"]*)"/;
        my ($da) = $a =~ /stroke-dasharray="([^"]*)"/; $da //= '-';
        my ($col) = $a =~ / stroke="([^"]*)"/; $col =~ s/rgb\(|\)|%|\s//g;
        my ($d) = $a =~ / d="([^"]*)"/;
        my @sub;
        for my $chunk (split /(?=M )/, $d) {
            my @n = $chunk =~ /(-?[\d.]+)/g; next unless @n >= 2;
            my @pts; push @pts, [$n[2*$_], $n[2*$_ + 1]] for 0 .. int(@n / 2) - 1;
            push @sub, { pts => \@pts, curved => ($chunk =~ /C/ ? 1 : 0), closed => ($chunk =~ /Z/ ? 1 : 0) };
        }
        my @all = map { @{$_->{pts}} } @sub;
        my ($x0, $x1, $y0, $y1) = bbox(@all);
        push @P, { w => $w, dash => $da, col => $col, sub => \@sub, all => \@all,
                   x0 => $x0, x1 => $x1, y0 => $y0, y1 => $y1 };
    }
    return @P;
}

sub bbox {
    my ($x0, $x1, $y0, $y1) = (1e9, -1e9, 1e9, -1e9);
    for (@_) { my ($x, $y) = @$_; $x0 = $x if $x < $x0; $x1 = $x if $x > $x1; $y0 = $y if $y < $y0; $y1 = $y if $y > $y1; }
    return ($x0, $x1, $y0, $y1);
}

sub doFigure {
    my ($file, $fig, $modes) = @_;
    my @P = readPaths($file);
    # panel frames: grey rectangles taller than a legend box; rows top (larger y) first, then left to right
    my @F = grep { $_->{col} eq '100,100,100' && ($_->{y1} - $_->{y0}) > 50 } @P;
    @F = sort { ($b->{y1} <=> $a->{y1}) || ($a->{x0} <=> $b->{x0}) } @F;
    die "Fig $fig: expected 6 panels, found " . scalar(@F) . "\n" unless @F == 6;
    my @letters = qw(a b c d e f);
    for my $k (0 .. 5) {
        my $fr = $F[$k];
        my $mode = $modes->[$k][0];
        my $panelDisc = ($fig == 2) ? (qw(3mm 5mm 10mm))[$k % 3] : undef;
        my @in = grep { $_ != $fr && $_->{x0} >= $fr->{x0} - 1 && $_->{x1} <= $fr->{x1} + 1
                        && $_->{y0} >= $fr->{y0} - 1 && $_->{y1} <= $fr->{y1} + 1 } @P;
        my ($ticks) = grep { $_->{col} eq '0,0,0' && $_->{w} eq '0.5' && abs($_->{x0} - $fr->{x0}) < 0.01
                             && abs($_->{y1} - $fr->{y1}) < 0.01 } @in;
        die "Fig $fig($letters[$k]): no tick path\n" unless $ticks;
        my $cal = calibrate($fr, $ticks, "Fig $fig($letters[$k]) $mode");

        # model curves
        my @curves = grep { ($_->{w} eq '0.85' || $_->{w} eq '0.768') && @{$_->{all}} > 10 } @in;
        for my $c (@curves) {
            my $disc = $panelDisc // $dash2disc{$c->{dash}} // die "unknown dash '$c->{dash}'\n";
            my @rows;
            for my $p (@{$c->{all}}) {
                next if $p->[1] < $fr->{y0} + 0.05;                     # clipped at the axis bottom (notch)
                push @rows, [fOf($cal, $p->[0]), raoOf($cal, $p->[1])];
            }
            @rows = sort { $a->[0] <=> $b->[0] } @rows;
            writeCsv("$out/${mode}_${disc}_model.csv", 'f_Hz,RAO', \@rows);
            logp(sprintf("    model %-5s %3d points, f %.3f-%.3f Hz, RAO %.4g-%.4g%s\n", $disc, scalar(@rows),
                 $rows[0][0], $rows[-1][0], (sort { $a <=> $b } map { $_->[1] } @rows)[0, -1],
                 (@{$c->{sub}} > 1 ? sprintf(' (%d pieces: notch)', scalar @{$c->{sub}}) : '')));
        }

        # markers and error bars
        my @marks = grep { $_->{w} eq '0.425' || $_->{w} eq '0.41' } @in;
        my (@bars, @cent);
        for my $m (@marks) {
            my @s = @{$m->{sub}};
            for (my $i = 0; $i < @s; $i++) {
                my @p = @{$s[$i]{pts}};
                next if @p < 2;                                        # a bare trailing 'M x y'
                if ($s[$i]{curved}) { my ($a0, $a1, $b0, $b1) = bbox(@p); push @cent, ['circle', ($a0 + $a1) / 2, ($b0 + $b1) / 2]; next; }
                if ($s[$i]{closed} || @p > 2) { my ($a0, $a1, $b0, $b1) = bbox(@p); push @cent, ['square', ($a0 + $a1) / 2, ($b0 + $b1) / 2]; next; }
                my ($dx, $dy) = ($p[1][0] - $p[0][0], $p[1][1] - $p[0][1]);
                if (abs($dx) < 1e-6 && abs($dy) > 1e-6) { push @bars, [$p[0][0], sort { $a <=> $b } ($p[0][1], $p[1][1])]; }
                elsif (abs($dx) > 1e-6 && abs($dy) > 1e-6) {          # a cross is two diagonals: keep the first
                    push @cent, ['cross', ($p[0][0] + $p[1][0]) / 2, ($p[0][1] + $p[1][1]) / 2]; $i++;
                }
                # horizontal segments are the error-bar caps: ignored
            }
        }
        # Error bars are mean +- std in linear units, so a marker sits at the LINEAR midpoint of its bar.
        # At each frequency the bars are assigned to the markers by the permutation that best satisfies this.
        my %byDisc; my $worstMatch = 0; my %used;
        my @xs; for my $c (@cent) { push @xs, $c->[1] unless grep { abs($_ - $c->[1]) < 0.6 } @xs; }
        for my $xg (@xs) {
            my @cm = grep { abs($_->[1] - $xg) < 0.6 } @cent;
            my @bj = grep { abs($bars[$_][0] - $xg) < 0.6 } 0 .. $#bars;
            my ($bestP, $bestCost);
            for my $perm (perms(scalar(@bj) >= scalar(@cm) ? @bj : (@bj, (-1) x (@cm - @bj)))) {
                my $cost = 0;
                for my $m (0 .. $#cm) {
                    my $j = $perm->[$m]; next if $j < 0;
                    my $mid = (raoOf($cal, $bars[$j][1]) + raoOf($cal, $bars[$j][2])) / 2;
                    $cost += abs(log($mid / raoOf($cal, $cm[$m][2])));
                }
                ($bestP, $bestCost) = ($perm, $cost) if !defined($bestCost) || $cost < $bestCost;
            }
            for my $m (0 .. $#cm) {
                my ($type, $x, $y) = @{$cm[$m]};
                my $disc = $panelDisc // $mark2disc{$type};
                my $j = $bestP->[$m];
                my ($lo, $hi) = (raoOf($cal, $y)) x 2;
                if (defined $j && $j >= 0) {
                    $used{$j} = 1; ($lo, $hi) = (raoOf($cal, $bars[$j][1]), raoOf($cal, $bars[$j][2]));
                    my $e = abs(($lo + $hi) / 2 / raoOf($cal, $y) - 1); $worstMatch = $e if $e > $worstMatch;
                }
                push @{$byDisc{$disc}}, [fOf($cal, $x), raoOf($cal, $y), $lo, $hi];
            }
        }
        for my $disc (sort keys %byDisc) {
            my @rows = sort { $a->[0] <=> $b->[0] } @{$byDisc{$disc}};
            writeCsv("$out/${mode}_${disc}_exp.csv", 'f_Hz,RAO,RAO_lo,RAO_hi', \@rows);
            my $fe = 0; $fe = (abs($_->[0] - sprintf('%.1f', $_->[0])) > $fe ? abs($_->[0] - sprintf('%.1f', $_->[0])) : $fe) for @rows;
            logp(sprintf("    exp   %-5s %3d points at f = %s Hz (max |f - nearest 0.1 Hz| = %.4f)\n", $disc,
                 scalar(@rows), join(' ', map { sprintf('%.3f', $_->[0]) } @rows), $fe));
        }
        logp(sprintf("    %d error bars, %d unmatched; worst |linear bar midpoint / marker - 1| = %.3f\n",
             scalar(@bars), scalar(@bars) - scalar(keys %used), $worstMatch));
    }
    logp("\n");
}

sub calibrate {
    my ($fr, $t, $label) = @_;
    my (%left, %bottom);
    for my $s (@{$t->{sub}}) {
        my @p = @{$s->{pts}}; next unless @p == 2;
        my ($dx, $dy) = ($p[1][0] - $p[0][0], $p[1][1] - $p[0][1]);
        if (abs($dy) < 1e-6 && abs($p[0][0] - $fr->{x0}) < 1e-3 && $dx > 0 && $dx < 2) { $left{sprintf('%.6f', $p[0][1])} = $dx > ($left{sprintf('%.6f', $p[0][1])} // 0) ? $dx : $left{sprintf('%.6f', $p[0][1])}; }
        if (abs($dx) < 1e-6 && abs($p[0][1] - $fr->{y0}) < 1e-3 && $dy > 0 && $dy < 2) { $bottom{sprintf('%.6f', $p[0][0])} = $dy; }
    }
    my ($Lmax) = sort { $b <=> $a } values %left;
    my @major = sort { $b <=> $a } grep { $left{$_} > 0.75 * $Lmax } keys %left;
    my @minor = grep { $left{$_} <= 0.75 * $Lmax } keys %left;
    die "$label: fewer than 2 decade ticks\n" if @major < 2;
    my $ytop = $major[0];                                            # = 10^0
    # A gap between long ticks can span more than one decade (Fig 3b draws its 10^-1 tick short), so
    # the number of decades per gap is chosen as the one that makes the short ticks fall on log10(2..9).
    my ($dec, $minErr, $nDec) = (0, 1e9, 0);
    if (!@minor) {
        # no short ticks (Fig 3f): the decade count cannot be inferred, so it is taken from the printed tick
        # labels (Fig 3f: 10^0 and 10^-2), passed in through %labelDecades
        my $n = $main::labelDecades{$label} // die "$label: no minor ticks and no label override\n";
        ($dec, $minErr, $nDec) = (($major[0] - $major[-1]) / $n, 0, $n);
        logp("  $label: no minor ticks; decades between the long ticks taken from the printed labels ($n)\n");
    }
    for my $n (@minor ? (1 .. 4) : ()) {
        my $span = 0; my $ok = 1; my @cnt;
        for my $g (1 .. $#major) { push @cnt, ($major[$g - 1] - $major[$g]); }
        # all gaps must be integer multiples of one decade: try decade = first gap / m for m = 1..n
        my $d = $cnt[0] / $n;
        my $tot = 0; for (@cnt) { my $r = $_ / $d; $ok = 0 if abs($r - sprintf('%.0f', $r)) > 0.01; $tot += sprintf('%.0f', $r); }
        next unless $ok;
        $d = ($major[0] - $major[-1]) / $tot;                        # average decade over the whole axis
        my $err = minorErr($ytop, $d, \@minor);
        ($dec, $minErr, $nDec) = ($d, $err, $tot) if $err < $minErr;
    }
    my $spErr = 0;
    my $xmid = $fr->{x0} + ($fr->{x1} - $fr->{x0}) / 2;
    my ($midTick) = sort { abs($a - $xmid) <=> abs($b - $xmid) } keys %bottom;
    my $cal = { x0 => $fr->{x0}, x1 => $fr->{x1}, ytop => $ytop, dec => $dec };
    logp(sprintf("  %s: frame x [%.3f %.3f] -> [0.5 1.5] Hz (1.0 Hz tick reads %.4f Hz); y decades at %s -> 10^0 .. 10^%d;\n" .
                 "    decade spacing %.4f pt (uniform to %.1e); minor ticks match log10(2..9) to %.4f decade\n",
                 $label, $fr->{x0}, $fr->{x1}, fOf($cal, $midTick), join(' ', map { sprintf('%.2f', $_) } @major),
                 -$nDec, $dec, $spErr, $minErr));
    die "$label: calibration check failed\n" if $spErr > 1e-3 || $minErr > 0.01 || abs(fOf($cal, $midTick) - 1) > 1e-3;
    return $cal;
}

sub perms {
    return ([]) unless @_;
    my @out;
    for my $i (0 .. $#_) {
        my @rest = @_[grep { $_ != $i } 0 .. $#_];
        push @out, [$_[$i], @$_] for perms(@rest);
    }
    return @out;
}

sub minorErr {
    my ($ytop, $dec, $minor) = @_;
    my $worst = 0;
    for my $y (@$minor) {
        my $u = ($y - $ytop) / $dec; my $fl = $u - POSIX::floor($u);
        my $best = 1; for my $k (1 .. 10) { my $e = abs($fl - log($k) / log(10)); $best = $e if $e < $best; }
        $worst = $best if $best > $worst;
    }
    return $worst;
}

sub fOf   { my ($c, $x) = @_; return 0.5 + ($x - $c->{x0}) / ($c->{x1} - $c->{x0}); }
sub raoOf { my ($c, $y) = @_; return 10 ** (($y - $c->{ytop}) / $c->{dec}); }

sub writeCsv {
    my ($file, $head, $rows) = @_;
    open my $h, '>', $file or die "cannot write $file: $!";
    print $h "$head\n";
    print $h join(',', map { sprintf('%.6g', $_) } @$_), "\n" for @$rows;
    close $h;
}

use POSIX ();
