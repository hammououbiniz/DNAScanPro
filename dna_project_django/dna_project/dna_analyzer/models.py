from django.db import models


class AnalysisHistory(models.Model):
    """Store past analysis sessions (optional feature)."""
    sequence_snippet = models.CharField(max_length=100, help_text="First 100 chars of sequence")
    seq_length = models.IntegerField()
    orf_count = models.IntegerField(default=0)
    gc_content = models.FloatField(default=0.0)
    created_at = models.DateTimeField(auto_now_add=True)

    class Meta:
        ordering = ['-created_at']
        verbose_name = 'Historique d\'analyse'
        verbose_name_plural = 'Historiques d\'analyses'

    def __str__(self):
        return f"Analyse #{self.pk} — {self.seq_length} nt — {self.created_at.strftime('%d/%m/%Y %H:%M')}"
