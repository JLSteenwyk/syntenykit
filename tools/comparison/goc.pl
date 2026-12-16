# Harness for the pinned Ensembl Compara scoring routines, supplied separately.
use strict;
use warnings;
use Time::HiRes qw(time);
require "./scoring.pl";
sub param { return $_[0]->{$_[1]} }
sub param_required { return $_[0]->{$_[1]} // die "Missing parameter" }
sub parsed_homologies { return $_[0]->{links} }
my $self=bless {number_neighbours=>2, allowed_gap=>1}, 'main';
my $genes={};
my @targets;
while (<STDIN>) {
    chomp;
    my ($id,$chrom,$position,$strand,$partner)=split /\t/;
    $genes->{neighbourhood}{member2pos}{$id}=[$chrom,$position];
    $genes->{neighbourhood}{pos2member}{$chrom}{$position}=$id;
    $genes->{gene_member_strand}{$id}=$strand;
    if (defined $partner) {
        $self->{links}{$id}{$partner}=$self->{links}{$partner}{$id}=1;
        push @targets,[$id,$partner];
    }
}
my @scores;
for (1..3) {
    my $start=time;
    @scores=();
    for my $pair (@targets) {
        my ($a,$b)=@$pair;
        my $f=$self->_calculate_goc($a,$b,1,$genes);
        my $r=$f==100 ? 0 : $self->_calculate_goc($b,$a,1,$genes);
        push @scores, $f>$r ? $f : $r;
    }
    print STDERR time-$start,"\n";
}
print "$_\n" for @scores;
